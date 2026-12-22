/*******************************************************************************
 * Copyright (C) 2022-2023 Olivier Delaneau
 *
 * Permission is hereby granted, free of charge, to any person obtaining a copy
 * of this software and associated documentation files (the "Software"), to deal
 * in the Software without restriction, including without limitation the rights
 * to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
 * copies of the Software, and to permit persons to whom the Software is
 * furnished to do so, subject to the following conditions:
 *
 * The above copyright notice and this permission notice shall be included in
 * all copies or substantial portions of the Software.
 *
 * THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
 * IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
 * FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
 * AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
 * LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
 * OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
 * SOFTWARE.
 ******************************************************************************/

#ifndef _HAPLOTYPE_SEGMENT_H
#define _HAPLOTYPE_SEGMENT_H

#include <utils/otools.h>
#include <objects/compute_job.h>
#include <objects/hmm_parameters.h>

#include <immintrin.h>
#include <type_traits>
#include <boost/align/aligned_allocator.hpp>

template <typename T>
using aligned_vector32 = std::vector<T, boost::alignment::aligned_allocator < T, 32 > >;

/*******************************************************************************/
/***  simd8<T>: HAP_NUMBER (8) lanes of T.                                    */
/***  float  -> one __m256 ; double -> a pair of __m256d (lanes 0-3, 4-7).    */
/***  Thin by-value wrapper; at -O3 it lowers to the same intrinsics as the   */
/***  hand-written code, so the float (default) path is unchanged.            */
/*******************************************************************************/

template <typename T> struct simd8;

template <> struct simd8<float> {
	__m256 v;
	static inline simd8 splat(float x) { return { _mm256_set1_ps(x) }; }
	static inline simd8 load (const float * p) { return { _mm256_load_ps(p) }; }
	static inline simd8 loadu(const float * p) { return { _mm256_loadu_ps(p) }; }
	inline void store(float * p) const { _mm256_store_ps(p, v); }
	friend inline simd8 fmadd(simd8 a, simd8 b, simd8 c) { return { _mm256_fmadd_ps(a.v, b.v, c.v) }; }
	friend inline simd8 operator*(simd8 a, simd8 b) { return { _mm256_mul_ps(a.v, b.v) }; }
	friend inline simd8 operator+(simd8 a, simd8 b) { return { _mm256_add_ps(a.v, b.v) }; }
	friend inline simd8 operator/(simd8 a, simd8 b) { return { _mm256_div_ps(a.v, b.v) }; }
};

template <> struct simd8<double> {
	__m256d lo, hi;
	static inline simd8 splat(double x) { return { _mm256_set1_pd(x), _mm256_set1_pd(x) }; }
	static inline simd8 load (const double * p) { return { _mm256_load_pd(p), _mm256_load_pd(p + 4) }; }
	static inline simd8 loadu(const double * p) { return { _mm256_loadu_pd(p), _mm256_loadu_pd(p + 4) }; }
	inline void store(double * p) const { _mm256_store_pd(p, lo); _mm256_store_pd(p + 4, hi); }
	friend inline simd8 fmadd(simd8 a, simd8 b, simd8 c) { return { _mm256_fmadd_pd(a.lo, b.lo, c.lo), _mm256_fmadd_pd(a.hi, b.hi, c.hi) }; }
	friend inline simd8 operator*(simd8 a, simd8 b) { return { _mm256_mul_pd(a.lo, b.lo), _mm256_mul_pd(a.hi, b.hi) }; }
	friend inline simd8 operator+(simd8 a, simd8 b) { return { _mm256_add_pd(a.lo, b.lo), _mm256_add_pd(a.hi, b.hi) }; }
	friend inline simd8 operator/(simd8 a, simd8 b) { return { _mm256_div_pd(a.lo, b.lo), _mm256_div_pd(a.hi, b.hi) }; }
};

//Left-to-right scalar reduction of the 8-lane probSumH; keeps the exact
//summation order the hand-written kernels used (float path stays bit-exact).
template <typename T> inline
T hsum8(const aligned_vector32<T> & a) {
	return a[0] + a[1] + a[2] + a[3] + a[4] + a[5] + a[6] + a[7];
}

//B1: bit lookup on a pre-hoisted matrix row pointer. Identical result to
//bitmatrix::get(row, col) with col=k, but the row base is computed once by the
//caller. The `__restrict` on the caller's row pointer lets the compiler keep the
//shared byte across the unrolled k's despite the float store in the same loop.
static inline bool hget(const unsigned char * __restrict r, unsigned int k) {
	return (r[k>>3] >> (7 - (k&7))) & 1;
}

template <typename T>
class haplotype_segment {
private:
	//EXTERNAL DATA
	hmm_parameters & M;
	genotype * G;
	bitmatrix Hhap, Hvar;

	//COORDINATES & CONSTANTS
	int segment_first;
	int segment_last;
	int locus_first;
	int locus_last;
	int ambiguous_first;
	int ambiguous_last;
	int missing_first;
	int missing_last;
	int transition_first;
	int transition_last;
	unsigned int n_cond_haps;
	unsigned int n_missing;

	//CURSORS
	int curr_segment_index;
	int curr_segment_locus;
	int curr_abs_locus;
	int prev_abs_locus;
	int curr_rel_locus;
	int curr_rel_locus_offset;
	int curr_abs_ambiguous;
	int curr_abs_transition;
	int curr_abs_missing;
	int curr_rel_missing;


	//DYNAMIC ARRAYS
	T probSumT;
	aligned_vector32 < T > prob;
	aligned_vector32 < T > probSumK;
	aligned_vector32 < T > probSumH;
	std::vector < aligned_vector32 < T > > Alpha;
	std::vector < aligned_vector32 < T > > AlphaSum;
	std::vector < int > AlphaLocus;
	aligned_vector32 < T > AlphaSumSum;
	std::vector < aligned_vector32 < T > > AlphaMissing;
	std::vector < aligned_vector32 < T > > AlphaSumMissing;
	T HProbs [HAP_NUMBER * HAP_NUMBER] __attribute__ ((aligned(32)));
	double DProbs [HAP_NUMBER * HAP_NUMBER * HAP_NUMBER * HAP_NUMBER] __attribute__ ((aligned(32)));

	//STATIC ARRAYS
	T sumHProbs;
	double sumDProbs;
	T g0[HAP_NUMBER], g1[HAP_NUMBER];
	T nt, yt;
	T mismatch;		//B9: cached mismatch (set once in ctor), reused by every kernel

	//INLINED AND UNROLLED ROUTINES
	void INIT_HOM();
	void INIT_AMB();
	void INIT_MIS();
	bool RUN_HOM(char);
	void RUN_AMB();
	void RUN_MIS();
	void COLLAPSE_HOM();
	void COLLAPSE_AMB();
	void COLLAPSE_MIS();
	void SUMK();
	void IMPUTE(std::vector < float > & );
	bool TRANS_HAP();
	bool TRANS_DIP_MULT();
	bool TRANS_DIP_ADD();
	void SET_FIRST_TRANS(std::vector < double > & );
	int SET_OTHER_TRANS(std::vector < double > & );

public:
	//CONSTRUCTOR/DESTRUCTOR
	haplotype_segment(genotype *, bitmatrix &, std::vector < unsigned int > &, window &, hmm_parameters &);
	~haplotype_segment();

	//void fetch();
	void forward();
	int backward(std::vector < double > &, std::vector < float > &);
};

/*******************************************************************************/
/*****************			HOMOZYGOUS GENOTYPE			************************/
/*******************************************************************************/

template <typename T> inline
void haplotype_segment<T>::INIT_HOM() {
	bool ag = VAR_GET_HAP0(MOD2(curr_abs_locus), G->Variants[DIV2(curr_abs_locus)]);
	const unsigned char * __restrict hrow = Hvar.row_ptr(curr_rel_locus+curr_rel_locus_offset);
	T * __restrict pptr = prob.data();		//B1(b): hoist prob base so stores don't force a reload of the vector pointer
	simd8<T> _sum = simd8<T>::splat(0.0f);
	for(int k = 0, i = 0 ; k != n_cond_haps ; ++k, i += HAP_NUMBER) {
		bool ah = hget(hrow, k);
		simd8<T> _prob = simd8<T>::splat((ag==ah)?1.0f:mismatch);
		_sum = _sum + _prob;
		_prob.store(pptr + i);
	}
	_sum.store(&probSumH[0]);
	probSumT = hsum8(probSumH);
}

template <typename T> inline
bool haplotype_segment<T>::RUN_HOM(char rare_allele) {
	bool ag = VAR_GET_HAP0(MOD2(curr_abs_locus), G->Variants[DIV2(curr_abs_locus)]);
	if (rare_allele < 0 || ag == rare_allele) {
		const unsigned char * __restrict hrow = Hvar.row_ptr(curr_rel_locus+curr_rel_locus_offset);
		T * __restrict pptr = prob.data();		//B1(b): hoist prob base out of the k-loop
		simd8<T> _sum0 = simd8<T>::splat(0.0f), _sum1 = simd8<T>::splat(0.0f);
		simd8<T> _sum2 = simd8<T>::splat(0.0f), _sum3 = simd8<T>::splat(0.0f);
		simd8<T> _tFreq = simd8<T>::load(&probSumH[0]) * simd8<T>::splat(yt / (n_cond_haps * probSumT));
		simd8<T> _nt = simd8<T>::splat(nt / probSumT);
		simd8<T> _emit[2] = { simd8<T>::splat(1.0f), simd8<T>::splat(mismatch) };
		const unsigned int agx = ag ? 0xFu : 0u;
		unsigned int n4 = n_cond_haps & ~3u, k = 0; int i = 0;
		for( ; k < n4 ; k += 4, i += 4*HAP_NUMBER) {
			//B1(c): 1 load + constant-shift extract of the 4 lanes' alleles; xor with the target
			//allele gives the 4 mismatch flags directly (saves 4 compares per 4 states).
			unsigned int mm = ((hrow[k>>3] >> (4 - (k & 4))) & 0xFu) ^ agx;
			simd8<T> _p0 = fmadd(simd8<T>::load(pptr+i+0*HAP_NUMBER), _nt, _tFreq) * _emit[(mm >> 3) & 1];
			simd8<T> _p1 = fmadd(simd8<T>::load(pptr+i+1*HAP_NUMBER), _nt, _tFreq) * _emit[(mm >> 2) & 1];
			simd8<T> _p2 = fmadd(simd8<T>::load(pptr+i+2*HAP_NUMBER), _nt, _tFreq) * _emit[(mm >> 1) & 1];
			simd8<T> _p3 = fmadd(simd8<T>::load(pptr+i+3*HAP_NUMBER), _nt, _tFreq) * _emit[ mm       & 1];
			_sum0 = _sum0 + _p0; _sum1 = _sum1 + _p1; _sum2 = _sum2 + _p2; _sum3 = _sum3 + _p3;
			_p0.store(pptr+i+0*HAP_NUMBER); _p1.store(pptr+i+1*HAP_NUMBER);
			_p2.store(pptr+i+2*HAP_NUMBER); _p3.store(pptr+i+3*HAP_NUMBER);
		}
		for( ; k != n_cond_haps ; ++k, i += HAP_NUMBER) {
			bool ah = hget(hrow, k);
			simd8<T> _p = fmadd(simd8<T>::load(pptr+i), _nt, _tFreq) * _emit[ag!=ah];
			_sum0 = _sum0 + _p;
			_p.store(pptr+i);
		}
		simd8<T> _sum = (_sum0 + _sum1) + (_sum2 + _sum3);
		_sum.store(&probSumH[0]);
		probSumT = hsum8(probSumH);
		return true;
	}
	return false;
}

template <typename T> inline
void haplotype_segment<T>::COLLAPSE_HOM() {
	bool ag = VAR_GET_HAP0(MOD2(curr_abs_locus), G->Variants[DIV2(curr_abs_locus)]);
	const unsigned char * __restrict hrow = Hvar.row_ptr(curr_rel_locus+curr_rel_locus_offset);
	T * __restrict pptr = prob.data();				//B1(b): hoist prob base out of the k-loop
	const T * __restrict psk = probSumK.data();		//B1(b): hoist probSumK base (read) so the prob store doesn't force a reload
	simd8<T> _sum0 = simd8<T>::splat(0.0f), _sum1 = simd8<T>::splat(0.0f);
	simd8<T> _sum2 = simd8<T>::splat(0.0f), _sum3 = simd8<T>::splat(0.0f);
	simd8<T> _tFreq = simd8<T>::splat(yt / n_cond_haps);						//Check divide by probSumT here!
	simd8<T> _nt = simd8<T>::splat(nt / probSumT);
	simd8<T> _emit[2] = { simd8<T>::splat(1.0f), simd8<T>::splat(mismatch) };
	const unsigned int agx = ag ? 0xFu : 0u;
	unsigned int n4 = n_cond_haps & ~3u, k = 0; int i = 0;
	for( ; k < n4 ; k += 4, i += 4*HAP_NUMBER) {
		unsigned int mm = ((hrow[k>>3] >> (4 - (k & 4))) & 0xFu) ^ agx;	//B1(c) + xor with target -> 4 mismatch flags
		simd8<T> _p0 = fmadd(simd8<T>::splat(psk[k+0]), _nt, _tFreq) * _emit[(mm >> 3) & 1];
		simd8<T> _p1 = fmadd(simd8<T>::splat(psk[k+1]), _nt, _tFreq) * _emit[(mm >> 2) & 1];
		simd8<T> _p2 = fmadd(simd8<T>::splat(psk[k+2]), _nt, _tFreq) * _emit[(mm >> 1) & 1];
		simd8<T> _p3 = fmadd(simd8<T>::splat(psk[k+3]), _nt, _tFreq) * _emit[ mm       & 1];
		_sum0 = _sum0 + _p0; _sum1 = _sum1 + _p1; _sum2 = _sum2 + _p2; _sum3 = _sum3 + _p3;
		_p0.store(pptr+i+0*HAP_NUMBER); _p1.store(pptr+i+1*HAP_NUMBER);
		_p2.store(pptr+i+2*HAP_NUMBER); _p3.store(pptr+i+3*HAP_NUMBER);
	}
	for( ; k != n_cond_haps ; ++k, i += HAP_NUMBER) {
		bool ah = hget(hrow, k);
		simd8<T> _p = fmadd(simd8<T>::splat(psk[k]), _nt, _tFreq) * _emit[ag!=ah];
		_sum0 = _sum0 + _p;
		_p.store(pptr+i);
	}
	simd8<T> _sum = (_sum0 + _sum1) + (_sum2 + _sum3);
	_sum.store(&probSumH[0]);
	probSumT = hsum8(probSumH);
}

/*******************************************************************************/
/*****************			HETEROZYGOUS GENOTYPE			********************/
/*******************************************************************************/

template <typename T> inline
void haplotype_segment<T>::INIT_AMB() {
	unsigned char amb_code = G->Ambiguous[curr_abs_ambiguous];
	for (int h = 0 ; h < HAP_NUMBER ; h ++) {
		g0[h] = HAP_GET(amb_code,h)?mismatch:1.0f;
		g1[h] = HAP_GET(amb_code,h)?1.0f:mismatch;
	}
	const unsigned char * __restrict hrow = Hvar.row_ptr(curr_rel_locus+curr_rel_locus_offset);
	T * __restrict pptr = prob.data();		//B1(b): hoist prob base out of the k-loop
	simd8<T> _emit[2] = { simd8<T>::loadu(&g0[0]), simd8<T>::loadu(&g1[0]) };
	simd8<T> _sum = simd8<T>::splat(0.0f);
	for(int k = 0, i = 0 ; k != n_cond_haps ; ++k, i += HAP_NUMBER) {
		bool ah = hget(hrow, k);
		simd8<T> _prob = _emit[ah];
		_sum = _sum + _prob;
		_prob.store(pptr + i);
	}
	_sum.store(&probSumH[0]);
	probSumT = hsum8(probSumH);
}

template <typename T> inline
void haplotype_segment<T>::RUN_AMB() {
	unsigned char amb_code = G->Ambiguous[curr_abs_ambiguous];
	for (int h = 0 ; h < HAP_NUMBER ; h ++) {
		g0[h] = HAP_GET(amb_code,h)?mismatch:1.0f;
		g1[h] = HAP_GET(amb_code,h)?1.0f:mismatch;
	}
	simd8<T> _sum0 = simd8<T>::splat(0.0f), _sum1 = simd8<T>::splat(0.0f);
	simd8<T> _sum2 = simd8<T>::splat(0.0f), _sum3 = simd8<T>::splat(0.0f);
	simd8<T> _tFreq = simd8<T>::load(&probSumH[0]) * simd8<T>::splat(yt / (n_cond_haps * probSumT));
	simd8<T> _nt = simd8<T>::splat(nt / probSumT);
	simd8<T> _emit[2] = { simd8<T>::loadu(&g0[0]), simd8<T>::loadu(&g1[0]) };
	const unsigned char * __restrict hrow = Hvar.row_ptr(curr_rel_locus+curr_rel_locus_offset);
	T * __restrict pptr = prob.data();		//B1(b): hoist prob base out of the k-loop
	unsigned int n4 = n_cond_haps & ~3u, k = 0; int i = 0;
	for( ; k < n4 ; k += 4, i += 4*HAP_NUMBER) {
		unsigned int nib = (hrow[k>>3] >> (4 - (k & 4))) & 0xFu;	//B1(c): 1 load + constant-shift extract of the 4 lanes' alleles
		bool ah0 = (nib >> 3) & 1;
		bool ah1 = (nib >> 2) & 1;
		bool ah2 = (nib >> 1) & 1;
		bool ah3 =  nib       & 1;
		simd8<T> _p0 = fmadd(simd8<T>::load(pptr+i+0*HAP_NUMBER), _nt, _tFreq) * _emit[ah0];
		simd8<T> _p1 = fmadd(simd8<T>::load(pptr+i+1*HAP_NUMBER), _nt, _tFreq) * _emit[ah1];
		simd8<T> _p2 = fmadd(simd8<T>::load(pptr+i+2*HAP_NUMBER), _nt, _tFreq) * _emit[ah2];
		simd8<T> _p3 = fmadd(simd8<T>::load(pptr+i+3*HAP_NUMBER), _nt, _tFreq) * _emit[ah3];
		_sum0 = _sum0 + _p0; _sum1 = _sum1 + _p1; _sum2 = _sum2 + _p2; _sum3 = _sum3 + _p3;
		_p0.store(pptr+i+0*HAP_NUMBER); _p1.store(pptr+i+1*HAP_NUMBER);
		_p2.store(pptr+i+2*HAP_NUMBER); _p3.store(pptr+i+3*HAP_NUMBER);
	}
	for( ; k != n_cond_haps ; ++k, i += HAP_NUMBER) {
		bool ah = hget(hrow, k);
		simd8<T> _p = fmadd(simd8<T>::load(pptr+i), _nt, _tFreq) * _emit[ah];
		_sum0 = _sum0 + _p;
		_p.store(pptr+i);
	}
	simd8<T> _sum = (_sum0 + _sum1) + (_sum2 + _sum3);
	_sum.store(&probSumH[0]);
	probSumT = hsum8(probSumH);
}

template <typename T> inline
void haplotype_segment<T>::COLLAPSE_AMB() {
	unsigned char amb_code = G->Ambiguous[curr_abs_ambiguous];
	for (int h = 0 ; h < HAP_NUMBER ; h ++) {
		g0[h] = HAP_GET(amb_code,h)?mismatch:1.0f;
		g1[h] = HAP_GET(amb_code,h)?1.0f:mismatch;
	}
	simd8<T> _sum0 = simd8<T>::splat(0.0f), _sum1 = simd8<T>::splat(0.0f);
	simd8<T> _sum2 = simd8<T>::splat(0.0f), _sum3 = simd8<T>::splat(0.0f);
	simd8<T> _tFreq = simd8<T>::splat(yt / n_cond_haps);
	simd8<T> _nt = simd8<T>::splat(nt / probSumT);
	simd8<T> _emit[2] = { simd8<T>::loadu(&g0[0]), simd8<T>::loadu(&g1[0]) };
	const unsigned char * __restrict hrow = Hvar.row_ptr(curr_rel_locus+curr_rel_locus_offset);
	T * __restrict pptr = prob.data();				//B1(b): hoist prob base out of the k-loop
	const T * __restrict psk = probSumK.data();		//B1(b): hoist probSumK base (read)
	unsigned int n4 = n_cond_haps & ~3u, k = 0; int i = 0;
	for( ; k < n4 ; k += 4, i += 4*HAP_NUMBER) {
		unsigned int nib = (hrow[k>>3] >> (4 - (k & 4))) & 0xFu;	//B1(c): 1 load + constant-shift extract of the 4 lanes' alleles
		bool ah0 = (nib >> 3) & 1;
		bool ah1 = (nib >> 2) & 1;
		bool ah2 = (nib >> 1) & 1;
		bool ah3 =  nib       & 1;
		simd8<T> _p0 = fmadd(simd8<T>::splat(psk[k+0]), _nt, _tFreq) * _emit[ah0];
		simd8<T> _p1 = fmadd(simd8<T>::splat(psk[k+1]), _nt, _tFreq) * _emit[ah1];
		simd8<T> _p2 = fmadd(simd8<T>::splat(psk[k+2]), _nt, _tFreq) * _emit[ah2];
		simd8<T> _p3 = fmadd(simd8<T>::splat(psk[k+3]), _nt, _tFreq) * _emit[ah3];
		_sum0 = _sum0 + _p0; _sum1 = _sum1 + _p1; _sum2 = _sum2 + _p2; _sum3 = _sum3 + _p3;
		_p0.store(pptr+i+0*HAP_NUMBER); _p1.store(pptr+i+1*HAP_NUMBER);
		_p2.store(pptr+i+2*HAP_NUMBER); _p3.store(pptr+i+3*HAP_NUMBER);
	}
	for( ; k != n_cond_haps ; ++k, i += HAP_NUMBER) {
		bool ah = hget(hrow, k);
		simd8<T> _p = fmadd(simd8<T>::splat(psk[k]), _nt, _tFreq) * _emit[ah];
		_sum0 = _sum0 + _p;
		_p.store(pptr+i);
	}
	simd8<T> _sum = (_sum0 + _sum1) + (_sum2 + _sum3);
	_sum.store(&probSumH[0]);
	probSumT = hsum8(probSumH);
}

/*******************************************************************************/
/*****************			MISSING GENOTYPE			************************/
/*******************************************************************************/

template <typename T> inline
void haplotype_segment<T>::INIT_MIS() {
	fill(prob.begin(), prob.end(), 1.0f/(HAP_NUMBER * n_cond_haps));
	fill(probSumH.begin(), probSumH.end(), 1.0f/HAP_NUMBER);
	probSumT = 1.0f;
}

template <typename T> inline
void haplotype_segment<T>::RUN_MIS() {
	T * __restrict pptr = prob.data();		//B1(b): hoist prob base out of the k-loop
	simd8<T> _sum0 = simd8<T>::splat(0.0f), _sum1 = simd8<T>::splat(0.0f);
	simd8<T> _sum2 = simd8<T>::splat(0.0f), _sum3 = simd8<T>::splat(0.0f);
	simd8<T> _tFreq = simd8<T>::load(&probSumH[0]) * simd8<T>::splat(yt / (n_cond_haps * probSumT));
	simd8<T> _nt = simd8<T>::splat(nt / probSumT);
	unsigned int n4 = n_cond_haps & ~3u, k = 0; int i = 0;
	for( ; k < n4 ; k += 4, i += 4*HAP_NUMBER) {
		simd8<T> _p0 = fmadd(simd8<T>::load(pptr+i+0*HAP_NUMBER), _nt, _tFreq);
		simd8<T> _p1 = fmadd(simd8<T>::load(pptr+i+1*HAP_NUMBER), _nt, _tFreq);
		simd8<T> _p2 = fmadd(simd8<T>::load(pptr+i+2*HAP_NUMBER), _nt, _tFreq);
		simd8<T> _p3 = fmadd(simd8<T>::load(pptr+i+3*HAP_NUMBER), _nt, _tFreq);
		_sum0 = _sum0 + _p0; _sum1 = _sum1 + _p1; _sum2 = _sum2 + _p2; _sum3 = _sum3 + _p3;
		_p0.store(pptr+i+0*HAP_NUMBER); _p1.store(pptr+i+1*HAP_NUMBER);
		_p2.store(pptr+i+2*HAP_NUMBER); _p3.store(pptr+i+3*HAP_NUMBER);
	}
	for( ; k != n_cond_haps ; ++k, i += HAP_NUMBER) {
		simd8<T> _p = fmadd(simd8<T>::load(pptr+i), _nt, _tFreq);
		_sum0 = _sum0 + _p;
		_p.store(pptr+i);
	}
	simd8<T> _sum = (_sum0 + _sum1) + (_sum2 + _sum3);
	_sum.store(&probSumH[0]);
	probSumT = hsum8(probSumH);
}

template <typename T> inline
void haplotype_segment<T>::COLLAPSE_MIS() {
	T * __restrict pptr = prob.data();				//B1(b): hoist prob base out of the k-loop
	const T * __restrict psk = probSumK.data();		//B1(b): hoist probSumK base (read)
	simd8<T> _sum0 = simd8<T>::splat(0.0f), _sum1 = simd8<T>::splat(0.0f);
	simd8<T> _sum2 = simd8<T>::splat(0.0f), _sum3 = simd8<T>::splat(0.0f);
	simd8<T> _tFreq = simd8<T>::splat(yt / n_cond_haps);
	simd8<T> _nt = simd8<T>::splat(nt / probSumT);
	unsigned int n4 = n_cond_haps & ~3u, k = 0; int i = 0;
	for( ; k < n4 ; k += 4, i += 4*HAP_NUMBER) {
		simd8<T> _p0 = fmadd(simd8<T>::splat(psk[k+0]), _nt, _tFreq);
		simd8<T> _p1 = fmadd(simd8<T>::splat(psk[k+1]), _nt, _tFreq);
		simd8<T> _p2 = fmadd(simd8<T>::splat(psk[k+2]), _nt, _tFreq);
		simd8<T> _p3 = fmadd(simd8<T>::splat(psk[k+3]), _nt, _tFreq);
		_sum0 = _sum0 + _p0; _sum1 = _sum1 + _p1; _sum2 = _sum2 + _p2; _sum3 = _sum3 + _p3;
		_p0.store(pptr+i+0*HAP_NUMBER); _p1.store(pptr+i+1*HAP_NUMBER);
		_p2.store(pptr+i+2*HAP_NUMBER); _p3.store(pptr+i+3*HAP_NUMBER);
	}
	for( ; k != n_cond_haps ; ++k, i += HAP_NUMBER) {
		simd8<T> _p = fmadd(simd8<T>::splat(psk[k]), _nt, _tFreq);
		_sum0 = _sum0 + _p;
		_p.store(pptr+i);
	}
	simd8<T> _sum = (_sum0 + _sum1) + (_sum2 + _sum3);
	_sum.store(&probSumH[0]);
	probSumT = hsum8(probSumH);
}

/*******************************************************************************/
/*****************					SUM Ks				************************/
/*******************************************************************************/

template <typename T> inline
void haplotype_segment<T>::SUMK() {
	const T * __restrict pin = prob.data();		//B1(b): hoist bases so the probSumK store doesn't force a prob reload
	T * __restrict pout = probSumK.data();
	int k = 0;
	if constexpr (std::is_same<T, float>::value) {
		//8 states at a time: transpose the 8x8 block in registers so that lane j of row h
		//holds prob[k+j][h], then add the rows in the scalar order h=0..7 (bit-exact, ~3x).
		for( ; k + 8 <= (int)n_cond_haps ; k += 8) {
			const float * p = pin + k*HAP_NUMBER;
			__m256 r0 = _mm256_load_ps(p+ 0), r1 = _mm256_load_ps(p+ 8), r2 = _mm256_load_ps(p+16), r3 = _mm256_load_ps(p+24);
			__m256 r4 = _mm256_load_ps(p+32), r5 = _mm256_load_ps(p+40), r6 = _mm256_load_ps(p+48), r7 = _mm256_load_ps(p+56);
			__m256 t0 = _mm256_unpacklo_ps(r0, r1), t1 = _mm256_unpackhi_ps(r0, r1), t2 = _mm256_unpacklo_ps(r2, r3), t3 = _mm256_unpackhi_ps(r2, r3);
			__m256 t4 = _mm256_unpacklo_ps(r4, r5), t5 = _mm256_unpackhi_ps(r4, r5), t6 = _mm256_unpacklo_ps(r6, r7), t7 = _mm256_unpackhi_ps(r6, r7);
			__m256 u0 = _mm256_shuffle_ps(t0, t2, 0x44), u1 = _mm256_shuffle_ps(t0, t2, 0xEE), u2 = _mm256_shuffle_ps(t1, t3, 0x44), u3 = _mm256_shuffle_ps(t1, t3, 0xEE);
			__m256 u4 = _mm256_shuffle_ps(t4, t6, 0x44), u5 = _mm256_shuffle_ps(t4, t6, 0xEE), u6 = _mm256_shuffle_ps(t5, t7, 0x44), u7 = _mm256_shuffle_ps(t5, t7, 0xEE);
			__m256 c0 = _mm256_permute2f128_ps(u0, u4, 0x20), c1 = _mm256_permute2f128_ps(u1, u5, 0x20), c2 = _mm256_permute2f128_ps(u2, u6, 0x20), c3 = _mm256_permute2f128_ps(u3, u7, 0x20);
			__m256 c4 = _mm256_permute2f128_ps(u0, u4, 0x31), c5 = _mm256_permute2f128_ps(u1, u5, 0x31), c6 = _mm256_permute2f128_ps(u2, u6, 0x31), c7 = _mm256_permute2f128_ps(u3, u7, 0x31);
			__m256 sum = _mm256_add_ps(_mm256_add_ps(_mm256_add_ps(_mm256_add_ps(_mm256_add_ps(_mm256_add_ps(_mm256_add_ps(c0, c1), c2), c3), c4), c5), c6), c7);
			_mm256_storeu_ps(pout + k, sum);
		}
	}
	for(int i = k*HAP_NUMBER ; k != (int)n_cond_haps ; ++k, i += HAP_NUMBER) {
		pout[k] = pin[i+0] + pin[i+1] + pin[i+2] + pin[i+3] + pin[i+4] + pin[i+5] + pin[i+6] + pin[i+7];
	}
}

/*******************************************************************************/
/*****************		TRANSITION COMPUTATIONS			************************/
/*******************************************************************************/

template <typename T> inline
bool haplotype_segment<T>::TRANS_HAP() {
	sumHProbs = 0.0f;
	unsigned int  curr_rel_segment_index = curr_segment_index-segment_first;
	yt = M.getForwardTransProb(AlphaLocus[curr_rel_segment_index - 1], prev_abs_locus);
	nt = 1.0f - yt;
	T fact1 = nt / AlphaSumSum[curr_rel_segment_index - 1];
	const T * __restrict pptr = prob.data();		//B1(b): hoist prob base out of the k-loop
	const T * __restrict aptr = Alpha[curr_rel_segment_index-1].data();
	//k outer / h1 inner: 8 independent accumulators instead of one serial add chain per h1
	//(latency-bound before). Each accumulator still sums over k in the same order (bit-exact).
	T fact2[HAP_NUMBER];
	for (int h1 = 0 ; h1 < HAP_NUMBER ; h1++) fact2[h1] = (AlphaSum[curr_rel_segment_index-1][h1]/AlphaSumSum[curr_rel_segment_index-1]) * yt / n_cond_haps;
	simd8<T> _sum[HAP_NUMBER];
	for (int h1 = 0 ; h1 < HAP_NUMBER ; h1++) _sum[h1] = simd8<T>::splat(0.0f);
	for (int k = 0 ; k < n_cond_haps ; k ++) {
		simd8<T> _beta = simd8<T>::load(pptr + k*HAP_NUMBER);
		const T * a = aptr + k*HAP_NUMBER;
		for (int h1 = 0 ; h1 < HAP_NUMBER ; h1++) {
			simd8<T> _alpha = simd8<T>::splat(a[h1] * fact1 + fact2[h1]);
			_sum[h1] = _sum[h1] + _alpha * _beta;
		}
	}
	for (int h1 = 0 ; h1 < HAP_NUMBER ; h1++) {
		_sum[h1].store(&HProbs[h1*HAP_NUMBER]);
		sumHProbs += HProbs[h1*HAP_NUMBER+0]+HProbs[h1*HAP_NUMBER+1]+HProbs[h1*HAP_NUMBER+2]+HProbs[h1*HAP_NUMBER+3]+HProbs[h1*HAP_NUMBER+4]+HProbs[h1*HAP_NUMBER+5]+HProbs[h1*HAP_NUMBER+6]+HProbs[h1*HAP_NUMBER+7];
	}
	return (std::isnan(sumHProbs) || std::isinf(sumHProbs) || sumHProbs < std::numeric_limits<T>::min());
}

template <typename T> inline
bool haplotype_segment<T>::TRANS_DIP_MULT() {
	sumDProbs= 0.0f;
	double scaling = 1.0 / sumHProbs;
	int t = 0;
	//Visit only the set diplotype bits, in increasing order as before
	for (unsigned long mp = G->Diplotypes[curr_segment_index-1] ; mp ; mp &= mp - 1) {
		const int pd = __builtin_ctzl(mp);
		for (unsigned long mn = G->Diplotypes[curr_segment_index] ; mn ; mn &= mn - 1) {
			const int nd = __builtin_ctzl(mn);
			DProbs[t] = (((double)HProbs[DIP_HAP0(pd)*HAP_NUMBER+DIP_HAP0(nd)]) * scaling) * ((double)(HProbs[DIP_HAP1(pd)*HAP_NUMBER+DIP_HAP1(nd)]) * scaling);
			sumDProbs += DProbs[t];
			t++;
		}
	}
	return (std::isnan(sumDProbs) || std::isinf(sumDProbs) || sumDProbs < std::numeric_limits<double>::min());
}

template <typename T> inline
bool haplotype_segment<T>::TRANS_DIP_ADD() {
	sumDProbs = 0.0f;
	double scaling = 1.0 / sumHProbs;
	int t = 0;
	//Visit only the set diplotype bits, in increasing order as before
	for (unsigned long mp = G->Diplotypes[curr_segment_index-1] ; mp ; mp &= mp - 1) {
		const int pd = __builtin_ctzl(mp);
		for (unsigned long mn = G->Diplotypes[curr_segment_index] ; mn ; mn &= mn - 1) {
			const int nd = __builtin_ctzl(mn);
			DProbs[t] = (((double)HProbs[DIP_HAP0(pd)*HAP_NUMBER+DIP_HAP0(nd)]) * scaling) + ((double)(HProbs[DIP_HAP1(pd)*HAP_NUMBER+DIP_HAP1(nd)]) * scaling);
			sumDProbs += DProbs[t];
			t++;
		}
	}
	return (std::isnan(sumDProbs) || std::isinf(sumDProbs) || sumDProbs < std::numeric_limits<double>::min());
}

template <typename T> inline
void haplotype_segment<T>::IMPUTE(std::vector < float > & missing_probabilities) {
	const unsigned char * __restrict hrow = Hvar.row_ptr(curr_rel_locus+curr_rel_locus_offset);
	const T * __restrict pptr = prob.data();		//B1(b): hoist prob base out of the k-loop
	simd8<T> _sumA[2] = { simd8<T>::splat(0.0f), simd8<T>::splat(0.0f) };
	simd8<T> _alphaSum = simd8<T>::splat(1.0f) / simd8<T>::load(&AlphaSumMissing[curr_rel_missing][0]);
	for(int k = 0, i = 0 ; k != n_cond_haps ; ++k, i += HAP_NUMBER) {
		bool ah = hget(hrow, k);
		simd8<T> _prob = simd8<T>::load(pptr + i);
		simd8<T> _alpha = simd8<T>::load(&AlphaMissing[curr_rel_missing][i]);
		_sumA[ah] = _sumA[ah] + (_alpha * _alphaSum) * _prob;
	}
	T * prob0 = reinterpret_cast<T*>(&_sumA[0]);
	T * prob1 = reinterpret_cast<T*>(&_sumA[1]);
	for (int h = 0 ; h < HAP_NUMBER ; h ++) {
		missing_probabilities[curr_abs_missing * HAP_NUMBER + h] = prob1[h] / (prob0[h]+prob1[h]);
	}
}

#endif
