//! Random streams of the Native generator: ChaCha8 keyed by a SplitMix64 hash of
//! `(seed, stage, a, b)`, so that every random quantity (a locus's root state,
//! its edge draw at a given redraw attempt, ...) has its own independent
//! stream and results do not depend on the thread count or on chunking.

use rand::{RngExt, SeedableRng};
use rand_chacha::ChaCha8Rng;

fn splitmix64(state: &mut u64) -> u64 {
    *state = state.wrapping_add(0x9E37_79B9_7F4A_7C15);
    let mut z = *state;
    z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
    z ^ (z >> 31)
}

/// The generator of stream `(seed, tag, a, b)`.
pub(crate) fn stream(seed: u64, tag: u64, a: u64, b: u64) -> ChaCha8Rng {
    let mut s = seed;
    for v in [tag, a, b] {
        let mut t = s ^ v.wrapping_mul(0xD6E8_FEB8_6659_FD93);
        s = splitmix64(&mut t);
    }
    let mut key = [0u8; 32];
    for chunk in key.chunks_mut(8) {
        chunk.copy_from_slice(&splitmix64(&mut s).to_le_bytes());
    }
    ChaCha8Rng::from_seed(key)
}

/// Uniform on `[0, 1)`.
#[inline]
pub(crate) fn uniform(rng: &mut ChaCha8Rng) -> f64 {
    rng.random::<f64>()
}
