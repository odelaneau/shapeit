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

#include <phaser/phaser_header.h>

#include <fstream>

using namespace std;

static string human_bytes(uint64_t b) {
	const char * unit[] = {"B", "KB", "MB", "GB", "TB"};
	double v = (double)b;
	int32_t u = 0;
	while (v >= 1024.0 && u < 4) { v /= 1024.0; u ++; }
	return stb.str(v, (u == 0) ? 0 : 2) + " " + unit[u];
}

static uint64_t proc_status_kb(const char * key) {
	ifstream fd("/proc/self/status");
	if (!fd.is_open()) return 0;
	string line;
	const size_t klen = string(key).size();
	while (getline(fd, line)) {
		if (line.compare(0, klen, key) == 0) {
			uint64_t kb = 0;
			for (size_t i = klen ; i < line.size() ; i ++) {
				if (line[i] >= '0' && line[i] <= '9') kb = kb*10 + (line[i]-'0');
				else if (kb) break;
			}
			return kb * 1024ULL;
		}
	}
	return 0;
}

void phaser::report_memory(const string & tag) {
	//Global haplotype bitmatrices
	const uint64_t bytes_Hhap_global = H.Hhap.n_bytes;
	const uint64_t bytes_Hvar_global = H.Hvar.n_bytes;

	//Per-thread HMM buffers (summed over live thread_hmms)
	uint64_t bytes_alpha = 0, bytes_beta = 0, bytes_vit = 0, bytes_hmm_bitmat = 0;
	for (uint32_t t = 0 ; t < thread_hmms.size() ; t ++) {
		hmm_scaffold * hs = thread_hmms[t];
		if (hs == NULL) continue;
		if (!hs->alpha.empty()) bytes_alpha += (uint64_t)hs->alpha.size() * hs->alpha[0].size() * sizeof(float);
		bytes_beta += (uint64_t)hs->beta.size() * sizeof(float);
		bytes_vit += (uint64_t)hs->viterbi_switch.size() * sizeof(uint8_t)
		           + (uint64_t)hs->viterbi_maxiprev.size() * sizeof(int32_t)
		           + (uint64_t)hs->viterbi_probs.size() * sizeof(float);
		bytes_hmm_bitmat += hs->Hvar.n_bytes + hs->Hhap.n_bytes;
	}

	//Conditioning-set neighbour lists
	uint64_t bytes_neighbour = 0;
	for (uint32_t h = 0 ; h < H.indexes_pbwt_neighbour.size() ; h ++)
		bytes_neighbour += (uint64_t)H.indexes_pbwt_neighbour[h].size() * sizeof(uint32_t)
		                 + sizeof(vector < uint32_t >);

	//Sparse genotypes (held twice: variant-major GRvar + individual-major GRind)
	uint64_t bytes_grvar = 0, bytes_grind = 0;
	for (uint32_t vr = 0 ; vr < G.GRvar_genotypes.size() ; vr ++)
		bytes_grvar += (uint64_t)G.GRvar_genotypes[vr].size() * sizeof(rare_genotype) + sizeof(vector < rare_genotype >);
	for (uint32_t i = 0 ; i < G.GRind_genotypes.size() ; i ++)
		bytes_grind += (uint64_t)G.GRind_genotypes[i].size() * sizeof(rare_genotype) + sizeof(vector < rare_genotype >);
	const uint64_t bytes_geno = bytes_grvar + bytes_grind;

	const uint64_t sum = bytes_Hhap_global + bytes_Hvar_global + bytes_alpha + bytes_beta
	                   + bytes_vit + bytes_hmm_bitmat + bytes_neighbour + bytes_geno;
	const uint64_t rss = proc_status_kb("VmRSS:");
	const uint64_t hwm = proc_status_kb("VmHWM:");

	const uint32_t nt = thread_hmms.size();
	const string per_thread = nt ? (" (" + human_bytes(bytes_alpha / nt) + "/thread x " + stb.str((int)nt) + ")") : "";

	vrb.title("Memory usage [" + tag + "]");
	vrb.bullet2("Global Hhap        = " + human_bytes(bytes_Hhap_global));
	vrb.bullet2("Global Hvar        = " + human_bytes(bytes_Hvar_global));
	vrb.bullet2("alpha (all threads)   = " + human_bytes(bytes_alpha) + per_thread);
	vrb.bullet2("viterbi (all threads) = " + human_bytes(bytes_vit));
	vrb.bullet2("Hvar+Hhap subsets (all threads) = " + human_bytes(bytes_hmm_bitmat));
	vrb.bullet2("beta (all threads)    = " + human_bytes(bytes_beta));
	vrb.bullet2("Neighbour lists    = " + human_bytes(bytes_neighbour));
	vrb.bullet2("GRvar_genotypes    = " + human_bytes(bytes_grvar) + " (variant-major)");
	vrb.bullet2("GRind_genotypes    = " + human_bytes(bytes_grind) + " (individual-major)");
	vrb.bullet("Tracked total = " + human_bytes(sum) + " | RSS = " + human_bytes(rss) + " | peak RSS (VmHWM) = " + human_bytes(hwm));
}

void * hmmcompute_callback(void * ptr) {
	phaser * S = static_cast< phaser * >( ptr );
	int32_t id_job, id_thread;

	pthread_mutex_lock(&S->mutex_workers);
	id_thread = S->i_threads ++;
	pthread_mutex_unlock(&S->mutex_workers);

	for(;;) {
		pthread_mutex_lock(&S->mutex_workers);
		id_job = S->i_jobs ++;
		if (id_job <= S->G.n_samples) vrb.progress("  * Processing", (id_job+1)*1.0/S->G.n_samples);
		pthread_mutex_unlock(&S->mutex_workers);
		if (id_job < S->G.n_samples) S->hmmcompute(id_job, id_thread);
		else pthread_exit(NULL);
	}
}

void phaser::hmmcompute(int32_t id_job, int32_t id_thread) {
	//Mapping storage events
	vector < vector < uint32_t > > cevents;
	G.mapUnphasedOntoScaffold(id_job, cevents);

	//Viterbi paths
	vector < int32_t > path0, path1;

	//Forward-Backward-Viterbi passes for hap0
	thread_hmms[id_thread]->setup(2*id_job+0);
	thread_hmms[id_thread]->viterbi(path0);
	double pf0 = thread_hmms[id_thread]->forward();
	if (id_job < 200) thread_hmms[id_thread]->measure_alpha_sparsity();
	thread_hmms[id_thread]->backward(cevents, path0);


	//Forward-Backward-Viterbi passes for hap1
	thread_hmms[id_thread]->setup(2*id_job+1);
	thread_hmms[id_thread]->viterbi(path1);
	double pf1 = thread_hmms[id_thread]->forward();
	if (id_job < 200) thread_hmms[id_thread]->measure_alpha_sparsity();
	thread_hmms[id_thread]->backward(cevents, path1);

	//Phase remaining unphased using viterbi [singletons, etc ...]
	G.phaseCoalescentViterbi(id_job, path0, path1, M, options.count("score-singletons"));
}

void phaser::phase() {
	//STEP1: haplotype selection
	vrb.title("PBWT pass");
	H.initialize(V,	options["pbwt-modulo"].as < double > (),
			options["pbwt-mdr"].as < double > (),
			options["pbwt-depth-common"].as < int32_t > (),
			options["pbwt-depth-rare"].as < int32_t > (),
			options["pbwt-mac"].as < int32_t > ());
	H.scanIBD2(V);
	H.select(V, G);

	//STEP2: HMM computations
	vrb.title("HMM computations");
	thread_hmms = vector < hmm_scaffold * > (nthreads);
	for(int32_t t = 0; t < nthreads ; t ++) thread_hmms[t] = new hmm_scaffold(V, G, H, M);
	report_memory("pre-HMM");
	if (nthreads > 1) {
		i_jobs = i_threads = 0;
		for (int32_t t = 0 ; t < nthreads ; t++) pthread_create( &id_workers[t] , NULL, hmmcompute_callback, static_cast<void *>(this));
		for (int32_t t = 0 ; t < nthreads ; t++) pthread_join( id_workers[t] , NULL);
	} else for (int32_t i = 0 ; i < G.n_samples ; i ++) {
		hmmcompute(i, 0);
		vrb.progress("  * Processing", (i+1)*1.0/G.n_samples);
	}
	report_memory("HMM peak");

	//Alpha sparsity summary (sampled over the first ~200 samples across all threads)
	{
		uint64_t nvar = 0; double s99 = 0, s999 = 0, s9999 = 0, sfrac = 0, sK = 0; uint32_t mx999 = 0;
		for (uint32_t t = 0 ; t < thread_hmms.size() ; t ++) {
			hmm_scaffold * hs = thread_hmms[t];
			if (hs == NULL) continue;
			nvar += hs->spars_nvar; s99 += hs->spars_sum_n99; s999 += hs->spars_sum_n999;
			s9999 += hs->spars_sum_n9999; sfrac += hs->spars_sum_frac999; sK += hs->spars_sum_nstates;
			if (hs->spars_max_n999 > mx999) mx999 = hs->spars_max_n999;
		}
		if (nvar > 0) {
			vrb.title("Alpha sparsity [sampled over " + stb.str((int)nvar) + " variant-columns]");
			vrb.bullet2("mean #states (all)       = " + stb.str(sK/nvar, 1));
			vrb.bullet2("mean #states for 99%     = " + stb.str(s99/nvar, 2));
			vrb.bullet2("mean #states for 99.9%   = " + stb.str(s999/nvar, 2) + " (max " + stb.str((int)mx999) + ")");
			vrb.bullet2("mean #states for 99.99%  = " + stb.str(s9999/nvar, 2));
			vrb.bullet("mean fraction of states for 99.9% = " + stb.str(100.0*sfrac/nvar, 1) + "%");
		}
	}

	for(int32_t t = 0; t < nthreads ; t ++) delete thread_hmms[t];
	thread_hmms.clear();
	vrb.bullet("Processing (" + stb.str(tac.rel_time()*1.0/1000, 2) + "s)");

	//STEP3: MERGE BACK ALL TOGETHER
	G.merge_by_transpose_I2V();
	report_memory("post-HMM");

	//VERBOSE
	vrb.bullet("Solving summary:");
	G.nmiss_total = G.nmiss_imputation + G.nmiss_families + G.nmiss_monomorphic;
	G.nhets_total = G.nhets_families + G.nhets_imputation + G.nhets_coalescent;
	vrb.bullet2("#Hets=" + stb.str(G.nhets_total) + " / Phased by HMM=" + stb.str(G.nhets_imputation) + ", PED=" + stb.str(G.nhets_families) + ", SING=" + stb.str(G.nhets_coalescent));
	vrb.bullet2("#Miss=" + stb.str(G.nmiss_total) + " / Imputed by HMM=" + stb.str(G.nmiss_imputation) + ", PED=" + stb.str(G.nmiss_families) + ", MONO=" + stb.str(G.nmiss_monomorphic));

}
