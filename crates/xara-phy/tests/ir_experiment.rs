//! Experiment: incremental redundancy (HARQ type II) on top of the xara turbo code.
//!
//! This is a coded-bit-level AWGN experiment (BPSK-equivalent, unit-variance noise).
//! It does NOT model OFDM, QAM bit reliabilities, fading or channel estimation.
//!
//! Run with:
//!   cargo test --release -p xara-phy --test ir_experiment -- --ignored --nocapture
//!
//! Compared schemes, all measured as "information bits delivered per channel bit sent":
//!   fixed-p : one transmission at puncture period p, failed frames are retransmitted
//!             from scratch (no combining). Best-of-all-p envelope = ideal link adaptation.
//!   chase   : first transmission at period P0, retransmissions repeat the same bits,
//!             LLRs are summed.
//!   ir      : first transmission at period P0, each retransmission adds parity bits that
//!             have not been sent yet (period 4, 2, 1 patterns), LLRs are combined.

use xara_phy::crc::crc16_genibus;
use xara_phy::decode::{EXTRINSIC_SCALE, ITERATIONS, MIN_ITERATIONS};
use xara_phy::fec::{frame_bits, turbo_encode, whiten};
use xara_phy::hf::level::{Bandwidth, Record};
use xara_phy::hf::{tables, whitening};
use xara_phy::turbo::{CrcCheck, Decoder, Kind, split};

struct Rng(u64);

impl Rng {
    fn next(&mut self) -> u64 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        self.0
    }
    fn unif(&mut self) -> f64 {
        ((self.next() >> 11) as f64 + 0.5) / (1u64 << 53) as f64
    }
    fn gauss(&mut self) -> f64 {
        let (a, b) = (self.unif(), self.unif());
        (-2.0 * a.ln()).sqrt() * (2.0 * std::f64::consts::PI * b).cos()
    }
}

/// Mother codeword layout (p = 1): for t in 0..k: [x, p1, p2], then 4 tail triples of [x1, p1, x2, p2].
/// Returns, for puncture period p, which mother-codeword positions are transmitted.
fn sent_mask(k: usize, p: usize) -> Vec<bool> {
    let mut m = Vec::with_capacity(3 * k + 12);
    for t in 0..k {
        m.push(true);
        m.push(p == 1 || t % p == 0);
        m.push(p == 1 || t % p == p / 2);
    }
    for _ in 0..12 {
        m.push(true);
    }
    m
}

fn count(m: &[bool]) -> usize {
    m.iter().filter(|&&b| b).count()
}

struct Ctx {
    k: usize,
    perm: Vec<u32>,
    mother: Vec<u8>, // full rate-1/3 codeword, as bits
    dec: Decoder,
    white: &'static [u8],
    bytes_k: usize,
}

impl Ctx {
    fn new(bw: Bandwidth, rec: Record, rng: &mut Rng) -> Self {
        let l = bw.level(rec);
        let k = l.k as usize;
        let t = &tables(bw)[rec.index()];
        // random payload with a valid CRC16 in the last two bytes
        let nb = k / 8;
        let mut frame: Vec<u8> = (0..nb - 2).map(|_| rng.next() as u8).collect();
        let crc = crc16_genibus(&frame).to_be_bytes();
        frame.extend(crc);
        let mut info = frame_bits(&frame, k);
        whiten(&mut info, whitening());
        let mother = turbo_encode(&info, &t.turbo, 1, 3 * k + 12);
        Self { k, perm: t.turbo.clone(), mother, dec: Decoder::new(Kind::Float), white: whitening(), bytes_k: nb }
    }

    fn try_decode(&self, llr: &[f64]) -> bool {
        let sp = split(llr, &self.perm, 1);
        let check = CrcCheck { white: self.white, nbytes: self.bytes_k };
        let d = self.dec.decode(&sp, &self.perm, ITERATIONS, EXTRINSIC_SCALE, Some((MIN_ITERATIONS, &check)));
        check.ok(&d.bits)
    }

    /// One noisy observation of the mother codeword bits at `snr_db` (per channel bit, BPSK).
    /// Positive LLR means bit 0, as in the xara tests.
    fn observe(&self, rng: &mut Rng, amp: f64) -> Vec<f64> {
        self.mother.iter().map(|&b| (1.0 - 2.0 * f64::from(b)) * amp + rng.gauss()).collect()
    }
}

#[derive(Clone, Copy, Debug)]
enum Scheme {
    Fixed(usize),
    Chase(usize),
    Ir(&'static [usize]),
}

/// Returns (success, channel bits sent).
fn run_frame(c: &Ctx, rng: &mut Rng, amp: f64, scheme: Scheme, max_tx: usize) -> (bool, usize) {
    let n_mother = 3 * c.k + 12;
    let mut acc = vec![0.0f64; n_mother];
    let mut sent_union = vec![false; n_mother];
    let mut bits = 0usize;
    let (p0, stages): (usize, Vec<usize>) = match scheme {
        Scheme::Fixed(p) => (p, vec![p]),
        Scheme::Chase(p) => (p, vec![p; max_tx]),
        Scheme::Ir(list) => (list[0], list.to_vec()),
    };
    let _ = p0;
    for (i, &p) in stages.iter().enumerate() {
        let mask = sent_mask(c.k, p);
        // bits actually put on the air in this transmission
        let tx_mask: Vec<bool> = match scheme {
            Scheme::Ir(_) => mask.iter().zip(&sent_union).map(|(&m, &u)| m && !u).collect(),
            _ => mask,
        };
        let obs = c.observe(rng, amp);
        for (j, &on) in tx_mask.iter().enumerate() {
            if on {
                acc[j] += obs[j];
                sent_union[j] = true;
            }
        }
        bits += count(&tx_mask);
        if c.try_decode(&acc) {
            return (true, bits);
        }
        if matches!(scheme, Scheme::Fixed(_)) || i + 1 >= max_tx {
            break;
        }
    }
    (false, bits)
}

const COARSE: &[usize] = &[10, 4, 2, 1];
const FINE: &[usize] = &[10, 8, 6, 5, 4, 3, 2, 1];

#[test]
#[ignore]
fn ir_vs_fixed_rate() {
    let bw = Bandwidth::Hz2300;
    let rec = Record::new(8).unwrap();
    let l = bw.level(rec);
    eprintln!("level {rec}: k={} n={} puncture_period={} (rate index {})", l.k, l.n(), l.puncture_period(), l.rate);

    let frames: usize = std::env::var("XARA_FRAMES").ok().and_then(|v| v.parse().ok()).unwrap_or(150);
    let mut rng = Rng(0x9E37_79B9_7F4A_7C15);
    let c = Ctx::new(bw, rec, &mut rng);
    let k = c.k as f64;
    let max_tx = 8;

    let (ok, _) = run_frame(&c, &mut rng, 6.0, Scheme::Fixed(1), max_tx);
    assert!(ok, "noise-free-ish decode failed: decoder wiring or LLR sign is wrong");

    let periods = [1usize, 2, 3, 4, 5, 6, 8, 10];
    let grid: Vec<f64> = (0..=18).map(|i| -3.0 + 0.5 * f64::from(i)).collect();
    let amp_of = |db: f64| (2.0 * 10f64.powf(db / 10.0)).sqrt();

    // goodput of fixed-rate ARQ (no combining) for every period on the whole grid
    let mut fixed = vec![vec![0.0f64; grid.len()]; periods.len()];
    for (pi, &p) in periods.iter().enumerate() {
        let n_p = count(&sent_mask(c.k, p)) as f64;
        for (gi, &db) in grid.iter().enumerate() {
            let ok = (0..frames).filter(|_| run_frame(&c, &mut rng, amp_of(db), Scheme::Fixed(p), max_tx).0).count();
            fixed[pi][gi] = ok as f64 / frames as f64 * k / n_p;
        }
    }
    // link adaptation that keeps a safety margin: picks the period that suits an SNR `margin_db` below the true one
    let la = |gi: usize, margin_db: f64| -> f64 {
        let est = grid[gi] - margin_db; // SNR the sender plans for
        let g_est = grid.iter().position(|&x| x >= est - 1e-9).unwrap_or(0);
        let g_est = if est < grid[0] { 0 } else { g_est };
        let pi = (0..periods.len()).max_by(|&a, &b| fixed[a][g_est].total_cmp(&fixed[b][g_est])).unwrap();
        fixed[pi][gi]
    };

    println!("Es/N0 dB | genie-LA | LA 2dB margin | LA 4dB margin | IR coarse | IR fine | IR fine / LA 2dB margin");
    for (gi, &db) in grid.iter().enumerate() {
        let genie = (0..periods.len()).map(|pi| fixed[pi][gi]).fold(0.0, f64::max);
        let (la2, la4) = (la(gi, 2.0), la(gi, 4.0));
        let mut eval = |list: &'static [usize]| -> f64 {
            let (mut ok, mut bits) = (0usize, 0usize);
            for _ in 0..frames {
                let (s, b) = run_frame(&c, &mut rng, amp_of(db), Scheme::Ir(list), max_tx);
                ok += s as usize;
                bits += b;
            }
            ok as f64 * k / bits as f64
        };
        let (ic, ifine) = (eval(COARSE), eval(FINE));
        println!(
            "{db:6.1}   | {genie:.3}    | {la2:.3}        | {la4:.3}        | {ic:.3}     | {ifine:.3}   | {:.2}",
            if la2 > 0.0 { ifine / la2 } else { f64::NAN }
        );
    }
}
