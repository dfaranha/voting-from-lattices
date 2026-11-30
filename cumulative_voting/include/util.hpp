#pragma once

#include <cstddef>

#include <algorithm>
#include <vector>
#include <map>
#include <iostream>

extern "C" {
#include "fips202.h"
}


namespace utils{

using P = parameters::poly_t;
using V = typename P::value_type;

P sample_ternary(uint8_t mode, uint8_t* hash){
	P p;
	const V pm = P::get_modulus(0) - 1u;
	uint8_t rnd[P::degree];
	V tmp[P::degree];
	if(hash == nullptr) nfl::fastrandombytes(rnd, P::degree); // TODO: remove randomness for null pointer
	else shake256(rnd,sizeof(rnd),hash,32);  // TODO: remove XOF after hashing
	for(std::size_t i=0;i<P::degree;i++){
		tmp[i] = rnd[i] <= mode ? pm + (rnd[i] & 2)  : 0u;
	}
	p.set(tmp, tmp+P::degree, true);
	return p;
}

void sample_uniform(P *out, uint8_t* hash, int j){

	size_t outlen = j*sizeof(P);
	uint8_t *rnd = (uint8_t*) malloc(outlen);
	//	uint8_t rnd[(j+1)*param_N*2];
	memset(rnd, 0, outlen); //TODO: change to incremental api.
	shake256(rnd,outlen,hash, 32);
	for(int i=0;i<j;i++){
		V * ptr = (V*) (rnd+i*sizeof(P));
		out[i].set(ptr, ptr+ P::degree, true);
	}
	free(rnd);
}

void sample_uniform_scalar_ntt(P *out, uint8_t* hash,int j){
	size_t outlen = j*sizeof(V);
	uint8_t *rnd = (uint8_t*) malloc(outlen);
	//	uint8_t rnd[(j+1)*param_N*2];
	memset(rnd, 0, outlen); //TODO: change to incremental api.
	shake256(rnd,outlen,hash, 32);
	for(int i=0;i<j;i++){
		V* ptr = (V*) (rnd + i*sizeof(V));
		fill(out[i].begin(), out[i].end(), *ptr);
	}
	free(rnd);
}


void poly_transpose(P &in){
	V tmp;
	V q = P::get_modulus(0);
	auto l = P::degree;
	in.data()[l/2] = q - in.data()[l/2];
	for(size_t i=1;i< l / 2;i++){
		tmp = in.data()[i];
		in.data()[i] = q - in.data()[l-i];
		in.data()[l-i] = q - tmp;
	}
}


void poly_inner_product_Zq(mpz_t &res, P &a, P &b){
	mpz_t tmp1, tmp2;
	mpz_init(tmp1);
	mpz_init(tmp2);
	for(size_t i=0;i<P::degree;i++){
		zq::to_mpz(tmp1, a.data()[i]);
		zq::to_mpz(tmp2, b.data()[i]);
		mpz_addmul(res, tmp1, tmp2);
	}
}



void galois_transform(P &out, P &p, size_t i){
	// re-think about implementation

	// check gcd(i,2*degree) == 1

	size_t l  = P::degree;

	if( gcd(l, i) != 1 ){
		cerr << "no such transformation" << endl;
		exit(-1);
		return;
	}

	V modulus = P::get_modulus(0);
	/* X^j -> X^(j i): a signed permutation, i odd, so each coefficient of
	 * res is written once (was: one full-polynomial add per coefficient). */
	P res;
	for(size_t j=0;j<l;j++){
		const V c = p.data()[j];
		if(c == 0) continue;
		const size_t ji = j*i;
		const size_t r = ji % l;
		res.data()[r] = ((ji / l) & 1) ? modulus - c : c;
	}
	out = res;
}

template<typename _Mn>
_Mn modInverse(_Mn a, _Mn m){
	_Mn m0 = m;
	_Mn y = 0, x = 1;

	if (m == 1)
		return 0;

	while (a > 1)
	{
		// q is quotient
		_Mn q = a / m;
		_Mn t = m;

		// m is remainder now, process same as
		// Euclid's algo
		m = a % m, a = t;
		t = y;

		// Update y and x
		y = x - q * y;
		x = t;
	}

	// Make x positive
	if (x < 0)
		x += m0;

	return x;
}

/* Slot permutation of X -> X^g in NTT form: slot s holds f(r_s), and
 * f(X^g) at r_s is f(r_s^g), the slot of r_s^g. Built once per g from NTT(X). */
inline const std::vector<uint32_t> &ntt_auto_perm(size_t g){
	/* A map, so that a reference returned for one g stays valid when
	 * another is added. */
	static std::map<size_t, std::vector<uint32_t>> cache;
	auto hit = cache.find(g);
	if(hit != cache.end()) return hit->second;
	P x; x.data()[1] = 1; x.ntt_pow_phi();
	std::vector<std::pair<V, uint32_t>> idx(P::degree);
	for(size_t s=0;s<P::degree;s++) idx[s] = {x.data()[s], (uint32_t) s};
	std::sort(idx.begin(), idx.end());
	std::vector<uint32_t> perm(P::degree);
	for(size_t s=0;s<P::degree;s++){
		V t = zq::powmod(x.data()[s], (V) g);
		auto it = std::lower_bound(idx.begin(), idx.end(), std::make_pair(t, (uint32_t) 0));
		if(it == idx.end() || it->first != t){ cerr << "ntt_auto_perm" << endl; exit(-1); }
		perm[s] = it->second;
	}
	return cache.emplace(g, std::move(perm)).first->second;
}

/* out = p(X^g) for p in NTT form, without leaving it. */
inline void ntt_automorphism(P &out, const P &p, size_t g){
	const auto &perm = ntt_auto_perm(g);
	P tmp;
	for(size_t s=0;s<P::degree;s++) tmp.data()[s] = p.data()[perm[s]];
	out = tmp;
}

void inv_galois_transform(P& out, P &p, int i){
	int l = P::degree;
	if( !gcd(l, i) ){
		cerr << "no such transformation" << endl;
		exit(-1);
		return;
	}
	i = modInverse(i, 2*l);
	ntt_automorphism(out, p, (size_t) i);
}


V _abs(V a){
	P::signed_value_type tmp1;
	BGV::util::center(tmp1, a, P::get_modulus(0), P::get_modulus(0) >> 1);
	return (V) (tmp1 < 0 ? -tmp1 : tmp1);
}

template<std::size_t LEN>
V inf_norm(std::array<P, LEN> &polyvec){
	V max_el = 0;
	V tmp = 0;
	for(auto &it : polyvec){
		for(auto &el : it){
			tmp =  _abs(el);
			max_el = max(max_el, tmp);
		}
	}

	return max_el;
}

P coeffs_sum(P const& poly){
	V sum = 0;
	for(auto &c : poly){
		sum += c;
		sum = sum;
	}
	return P{sum};
}

}

