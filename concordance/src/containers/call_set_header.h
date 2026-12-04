/*******************************************************************************
 * Copyright (C) 2022-2026 Simone Rubinacci
 * Copyright (C) 2022-2026 Olivier Delaneau
 *
 * MIT Licence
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

#ifndef _CALLSET_H
#define _CALLSET_H

#include <utils/otools.h>

#define N_BIN_CAL 100

// Statistics are kept for all variants, and separately for SNPs and indels.
enum variant_class { VC_ALL = 0, VC_SNP = 1, VC_INDEL = 2, N_VARIANT_CLASSES = 3 };

// Concordance and r2 for one variant class, summed over all --input lines. P1 = ploidy + 1.
struct class_stats {
	// Per sample: counts by [ind2gpos[i] + genotype], filtered and r2 by [i]
	std::vector < unsigned long int > spl_errors, spl_totals, spl_val_totals;
	std::vector < unsigned long int > spl_filtered;
	std::vector < stats2D > spl_r2_ds, spl_r2_gt;
	// Per AF bin or group: counts by [P1 * bin + genotype], the rest by [bin]
	std::vector < unsigned long int > bin_errors, bin_totals, bin_val_totals;
	std::vector < unsigned long int > bin_filtered;
	std::vector < stats2D > bin_r2_ds, bin_r2_gt;
	std::vector < stats2D_ci_by_y<3> > bin_r2_ds_ci;	// --out-r2-ci only: DS r2 with its interval
	std::vector < stats1D > bin_freq;
	// Per calibration bin of max(GP): [P1 * bin + genotype]
	std::vector < unsigned long int > cal_errors, cal_totals;

	void allocate(int n_samples, int n_genotype_slots, int n_bins, int P1, bool with_ci);
	// usable validation genotype
	void add_validation(int gpos, int bin, int truth, int P1);
	// validation genotype compared with the imputed best guess
	void add_comparison(int i, int gpos, int bin, int cal_bin, int truth, int esti, float ds, float maf, int P1);
	// imputed genotype removed by --min-tar-gp
	void add_filtered(int i, int bin);
};

// Log counts for one --input line and one GP filter
struct line_summary {
	unsigned long int n_sites_validated = 0;   // sites with >= 1 compared genotype
	unsigned long int n_sites_all_validated = 0;
	unsigned long int n_sites_validated_class[N_VARIANT_CLASSES] = {};
	unsigned long int n_compared[N_VARIANT_CLASSES] = {};
	unsigned long int n_errors[N_VARIANT_CLASSES] = {};
	// Rejected genotypes by getTruth / getMostLikely code: [1] for -1 ... [5] for -5
	unsigned long int truth_rejected[6] = {};
	unsigned long int esti_rejected[6] = {};
};

// Log counts for one --input line, the same for every GP filter
struct line_sites {
	unsigned long int n_sites = 0;           // biallelic SNPs and indels in the three files
	unsigned long int n_no_bin = 0;          // no AF bin or group
	unsigned long int n_unusable = 0;        // missing or malformed fields
	unsigned long int n_not_biallelic = 0;
	bool nan_reported = false;
};

// BCF for --out-rej-sites, --out-conc-sites or --out-disc-sites (header of the frequency file)
struct site_writer {
	htsFile * fp = nullptr;
	bcf_hdr_t * hdr = nullptr;
	std::string label, index;

	void open(const std::string & filename, const std::string & mode, int nthreads, bcf_hdr_t * hdr_in, const std::string & _label);
	void write(bcf1_t * line);
	void close();
};

// Result of one site for one GP filter. Per-site outputs: rejected if no genotype was
// compared, else discordant if a compared genotype is, else concordant.
struct site_outcome {
	long int n_concordant = 0, n_discordant = 0, n_compared = 0;
};

// Statistics and outputs for one --min-tar-gp value
struct gp_evaluation {
	float gp_filter = 0.0f;
	std::string out_prefix;
	class_stats stats[N_VARIANT_CLASSES];
	line_summary summary;                    // reset for each --input line
	unsigned long int n_sites_validated = 0; // over all --input lines
	stats2D r2_site;                         // DS r2 of the current site
	std::unique_ptr < output_file > r2_sites;
	site_writer rejected_sites, concordant_sites, discordant_sites;
};

// Samples compared, as the name and index arrays of bcf_hdr_subset / bcf_subset
struct sample_subset {
	// imputed: N samples
	char ** esti_names = nullptr;
	int n_esti = 0;
	int * esti_imap = nullptr;
	// validation: K <= N distinct samples (imputed samples can share one with --samples)
	char ** truth_names = nullptr;
	int n_truth = 0;
	int * truth_imap = nullptr;

	void clear();
	~sample_subset() { clear(); }
};

// HTSlib buffers, reused across records
struct record_buffers {
	int * truth = nullptr; int n_truth_arr = 0;  // validation PL, or GT with --gt-val
	int * dp = nullptr; int n_dp_arr = 0;
	int * esti_gt = nullptr; int n_esti_gt_arr = 0;
	float * esti_ds = nullptr; int n_esti_ds_arr = 0;
	float * esti_gp = nullptr; int n_esti_gp_arr = 0;
	int * esti_pl = nullptr; int n_esti_pl_arr = 0; // target PL, only with --gt-tar --min-tar-gp
	float * af = nullptr; int n_af_arr = 0;
	int * itmp = nullptr; int n_itmp_arr = 0;
	// values per sample in the current record
	int n_truth = 0, n_dp = 0, n_esti_gt = 0, n_esti_ds = 0, n_esti_gp = 0;

	~record_buffers();
};

// Command line options used by readData
struct read_options {
	std::string af_tag;
	bool gt_validation, gt_target, use_gp_filter, use_alt_af;
	bool out_r2_per_site, out_r2_ci, out_rej_sites, out_conc_sites, out_disc_sites;
	int nthreads, compression_level;
};

class call_set {
public:
	// Sample IDs [N] & Bins [L]
	int N, L, D;
	float T;
	bool use_subset_samples;
	std::vector < std::string > subset_samples;
	// Truth-side sample ID per row of subset_samples. When --samples provides
	// only one column for a row, the entry equals the imputed-side ID. When
	// --samples is not provided, this is populated alongside subset_samples
	// with identical values during readData initialisation.
	std::vector < std::string > subset_samples_truth;
	// For each row i of subset_samples, the column index within the truth-subset
	// FORMAT arrays (e.g. dp[imputed_to_truth_col[i]],
	// truth[ploidy_t_record * imputed_to_truth_col[i]]). Multiple imputed
	// rows share a column when they alias the same truth sample.
	std::vector < int > imputed_to_truth_col;

	std::vector < std::string > samples;
	std::vector < double > bins;

	int fploidy;
	std::vector< int > ploidy_samples;
	std::vector< int > ind2gpos;
	int n_haploid = 0, 	n_diploid = 0, ploidy = 0;

	// R2 per group
	std::vector < std::string > rsquared_str;
	int n_fields_in_group_files;
	std::map < std::string, std::pair < int, bool > > site2grp;

	// One per GP threshold
	std::vector < gp_evaluation > evaluations;

	//
	call_set ();
	~call_set();

	//
	void initialize(std::vector < double >,double, int); //bins
	void initialize(double, int); //allele-counts
	void initialize(std::vector < int >,double, int); //bins
	void initialize(std::string, double, int); //groups

	void setTargets(std::string fsamples);
	int getTruth(float, float);
	int getCalibrationBin(float , float );
	int getFrequencyBin(float);
	int getTruth(float, float, float, int, int);
	int getMostLikely(const float , const float , const float, const float);
	int getMostLikely(const float , const float , const float , const float, const int, const float);
	int getCalibrationBin(float , float , float );

	//
	// Reads the input files once for all GP filters; the outputs of gp_filters[t] start with out_prefixes[t].
	void readData(std::vector < std::string > &, std::vector < std::string > &, std::vector < std::string > &, std::vector < std::string > &, bpo::variables_map&, const std::vector < float > & gp_filters, const std::vector < std::string > & out_prefixes);
	void writeData(const gp_evaluation & ev);

private:
	// Reading steps (call_set_reading.cpp)
	void open_inputs(bcf_srs_t * sr, const std::array < std::string, 3 > & fnames, const read_options & opt);
	void select_samples(bcf_srs_t * sr, const std::string & ftruth, const std::string & festimated, bool from_samples_file);
	void subset_headers(bcf_srs_t * sr, bcf_hdr_t *& hdr_truth, bcf_hdr_t *& hdr_estimated, const std::string & error_context);
	void read_ploidy(bcf_hdr_t * hdr_estimated, const std::string & festimated, const std::string & region);
	void set_allele_count_bins(bcf_srs_t * sr, const std::string & ffrequencies, const std::string & region, const bpo::variables_map & options);
	void allocate_stats(bool with_ci);
	bool read_frequency(bcf_hdr_t * hdr_f, bcf1_t * line_f, const std::string & af_tag, float & af);
	int site_bin(bcf_hdr_t * hdr_truth, bcf1_t * line_t, float maf);
	bool read_site_fields(bcf_hdr_t * hdr_truth, bcf1_t * line_t, bcf_hdr_t * hdr_estimated, bcf1_t * line_e, const read_options & opt);
	void read_truth(bool gt_validation, bool flip);
	void read_estimates(const read_options & opt, bool flip, line_sites & sites);
	void evaluate_site(gp_evaluation & ev, int line_type, int bin, float maf, site_outcome & outcome);
	void write_site_r2(gp_evaluation & ev, bcf_hdr_t * hdr_f, bcf1_t * line_f, bcf1_t * line_e, float maf);
	void open_site_outputs(gp_evaluation & ev, bcf_hdr_t * hdr_f, const read_options & opt, bool first_line);
	void close_site_outputs(gp_evaluation & ev);
	void print_line_summary(const gp_evaluation & ev, const line_sites & sites, const read_options & opt, bool any_validated);

	// Writing steps (call_set_writing.cpp)
	void write_sample_table(output_file & fd, const class_stats & s, const std::string & title, const std::string & label);
	void write_bin_table(output_file & fd, const class_stats & s, const std::string & title, const std::string & label);
	void write_calibration_table(output_file & fd, const class_stats & s, const std::string & title, const std::string & label);

	sample_subset subset;
	record_buffers buf;
	// Values at the current site
	std::vector < float > GLs, GPs;   // by ind2gpos[i] + genotype
	std::vector < float > DSs;        // by sample
	std::vector < int > GTs, DPs;     // by sample
};

// Bin b holds max(GP) in [b/N_BIN_CAL, (b+1)/N_BIN_CAL), the range writeData labels it with; the
// last bin also holds GP = 1. The small offset keeps 3-decimal GPs that sit on a bin edge (e.g.
// 0.53, parsed as 0.52999997f) in the bin that starts there.
inline
int call_set::getCalibrationBin(float gp0, float gp1) {
	float maxv = 0.0f;
	if (gp0 > maxv) { maxv = gp0; }
	if (gp1 > maxv) { maxv = gp1; }
	return std::min((int)(maxv * N_BIN_CAL + 1e-3f), N_BIN_CAL-1);
}

inline
int call_set::getCalibrationBin(float gp0, float gp1, float gp2) {
	//should not be affected by ploidy: gp1=gp2 with ploidy=1
	return std::min((int)(fmaxf(gp0, fmaxf(gp1, gp2)) * N_BIN_CAL + 1e-3f), N_BIN_CAL-1);
}

inline
int call_set::getTruth(float pl0, float pl1) {
	if (pl0 < 0.0f || pl1 < 0.0f) return -3;
	float sc = 1.0f / (pl0 + pl1);
	float p0 = pl0 * sc;
	float p1 = pl1 * sc;
	// Not certain enough about truth:
	if (p0 < T && p1 < T) return -4;
	// Certain enough about it:
	if (p0 > p1) return 0;
	if (p1 > p0) return 1;
	return -1;
}

inline
int call_set::getTruth(float pl0, float pl1, float pl2, int dp, int ploidy) {
	if (dp == bcf_int32_missing) return -5;
	if (dp < D) return -2;

	if (ploidy==1) return getTruth(pl0, pl1);


	if (pl0 < 0.0f || pl1 < 0.0f || pl2 < 0.0f) return -3;
	float sc = 1.0 / (pl0 + pl1 + pl2);
	float p0 = pl0 * sc;
	float p1 = pl1 * sc;
	float p2 = pl2 * sc;
	// Not certain enough about truth:
	if (p0 < T && p1 < T && p2 < T) return -4;
	// Certain enough about it:
	if (p0 > p1 && p0 > p2) return 0;
	if (p1 > p0 && p1 > p2) return 1;
	if (p2 > p0 && p2 > p1) return 2;
	return -1;
}

inline
int call_set::getFrequencyBin(float prob) {
	for (int b = 1 ; b < bins.size() ; b ++) {
		if (prob > bins[b-1] && prob <= bins[b]) return b-1;
	}
	return -1;
}

inline
int call_set::getMostLikely(const float gp0, const float gp1, const float ds, const float gp_filter) {
	if (gp0 < 0.0f || gp0 > 1.0f + 1e-7) return -3;
	if (gp1 < 0.0f || gp1 > 1.0f + 1e-7) return -3;
	// after the GP checks, so that a missing genotype (GPs and DS set to -1) counts as a missing GP
	if (!(ds >= 0.0f && ds <= 1.0f + 1e-7)) return -2;

	if (std::max(gp0, gp1) < gp_filter) return -4;

	if (gp0 > gp1) return 0;
	if (gp1 > gp0) return 1;

	return -1;
}

inline
int call_set::getMostLikely(const float gp0, const float gp1, const float gp2, float ds, const int ploidy, const float gp_filter) {
	if (ploidy == 1) return getMostLikely(gp0,gp1,ds, gp_filter);

	if (gp0 < 0.0f || gp0 > 1.0f + 1e-7) return -3;
	if (gp1 < 0.0f || gp1 > 1.0f + 1e-7) return -3;
	if (gp2 < 0.0f || gp2 > 1.0f + 1e-7) return -3;
	if (!(ds >= 0.0f && ds <= 2.0f + 1e-7)) return -2;

	if (std::max({gp0, gp1, gp2}) < gp_filter) return -4;

	if (gp0 > gp1 && gp0 > gp2) return 0;
	if (gp1 > gp0 && gp1 > gp2) return 1;
	if (gp2 > gp0 && gp2 > gp1) return 2;

	// tied GPs: no best guess, as for haploid genotypes and in getTruth
	return -1;
}

#endif
