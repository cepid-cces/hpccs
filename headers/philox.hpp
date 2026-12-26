/*
 * philox.hpp
 *
 * Item P10: counter-based random numbers (Philox4x32-10, Salmon et al.,
 * "Parallel random numbers: as easy as 1, 2, 3", SC'11; the generator of
 * the Random123 library).
 *
 * Philox maps a (counter, key) pair to 4 pseudo-random 32-bit words with no
 * internal state. Trajectory id therefore gets its numbers directly from its
 * index: nothing is pre-generated or stored, any thread can compute them in
 * any order, and the result does not depend on the number of threads.
 */

#ifndef PHILOX_HPP_
#define PHILOX_HPP_

#include <cstdint>

namespace philox {

struct u32x4 { uint32_t v[4]; };

inline void mulhilo32(uint32_t a, uint32_t b, uint32_t &hi, uint32_t &lo){
	const uint64_t p = uint64_t(a) * uint64_t(b);
	hi = uint32_t(p >> 32);
	lo = uint32_t(p);
}

// Philox4x32 with 10 rounds (the Random123 default and its "Crush-resistant"
// round count).
inline u32x4 philox4x32_10(u32x4 ctr, uint32_t k0, uint32_t k1){
	const uint32_t M0 = 0xD2511F53u, M1 = 0xCD9E8D57u;
	const uint32_t W0 = 0x9E3779B9u, W1 = 0xBB67AE85u;
	uint32_t *c = ctr.v;
	for (int r = 0; r < 10; ++r){
		if (r > 0){ k0 += W0; k1 += W1; }
		uint32_t hi0, lo0, hi1, lo1;
		mulhilo32(M0, c[0], hi0, lo0);
		mulhilo32(M1, c[2], hi1, lo1);
		const uint32_t n0 = hi1 ^ c[1] ^ k0;
		const uint32_t n2 = hi0 ^ c[3] ^ k1;
		c[0] = n0; c[1] = lo1; c[2] = n2; c[3] = lo0;
	}
	return ctr;
}

// Uniform double in [0,1) with 53-bit resolution from two 32-bit words
// (same construction as genrand_res53 of the Mersenne Twister).
inline double res53(uint32_t a, uint32_t b){
	return ((a >> 5) * 67108864.0 + (b >> 6)) * (1.0 / 9007199254740992.0);
}

// The 4 uniforms of one Monte Carlo trajectory: u[0] for the impact
// parameter, u[1..3] for the orientation. Counter = (index, 0|1, 0, 0).
inline void uniform4(uint32_t index, uint32_t k0, uint32_t k1, double u[4]){
	const u32x4 a = philox4x32_10(u32x4{{index, 0u, 0u, 0u}}, k0, k1);
	const u32x4 b = philox4x32_10(u32x4{{index, 1u, 0u, 0u}}, k0, k1);
	u[0] = res53(a.v[0], a.v[1]);
	u[1] = res53(a.v[2], a.v[3]);
	u[2] = res53(b.v[0], b.v[1]);
	u[3] = res53(b.v[2], b.v[3]);
}

} // namespace philox

#endif /* PHILOX_HPP_ */
