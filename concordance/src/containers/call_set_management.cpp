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

#include "call_set_header.h"

call_set::call_set () : N(0), L(0), D(0), T(0), use_subset_samples(false), fploidy(2), n_haploid(0), n_diploid(0), ploidy(2), n_fields_in_group_files(0) {}

void call_set::initialize(std::vector < double > _maf_bins,double _T, int _D) {
	vrb.title("Initializing engine based on allele frequency bins:");
	use_subset_samples=false;
	T = _T;
	D = _D;
	bins = _maf_bins;
	L = bins.size() - 1;

	site2grp.clear();
	rsquared_str.clear();
	vrb.bullet("Validation GL Probs	>= " + stb.str(T));
	vrb.bullet("Validation Depth 	>= " + stb.str(D));
	vrb.bullet("#AF bins = " + stb.str(L));
	vrb.bullet("AF bins [" + stb.str(bins) + "]");
}

void call_set::initialize(double _T, int _D) {
	vrb.title("Initializing engine based on allele frequency bins:");
	use_subset_samples=false;
	T = _T;
	D = _D;

	site2grp.clear();
	rsquared_str.clear();
	vrb.bullet("Validation GL Probs	>= " + stb.str(T));
	vrb.bullet("Validation Depth 	>= " + stb.str(D));
	//vrb.bullet("#AF bins = " + stb.str(L));
	//vrb.bullet("AC bins [" + stb.str(ac_bins) + "]");
}




void call_set::initialize(std::string fgrps, double _T, int _D) {
	vrb.title("Initializing engine based on groups:");
	use_subset_samples=false;
	T = _T;
	D = _D;
	bins.clear();
	L = 0;

	//Read site2groups
	std::string buffer;
	input_file fd (fgrps);
	if (fd.fail()) vrb.error("Cannot open the groups file [" + fgrps + "]");
	std::vector < std::string > tokens;
	std::map < std::string, std::pair < int, bool > > :: iterator itG;
	rsquared_str.clear();
	while (getline(fd, buffer, '\n'))
	{
		const int n_tokens = stb.split(buffer, tokens);
		if (n_tokens == 3 || n_tokens == 5)
		{
			if (n_fields_in_group_files == 0) n_fields_in_group_files = n_tokens;
			if (n_fields_in_group_files!=n_tokens) vrb.error("Group file is not well formatted. Requested 3 or 5 columns for all sites: CHR\tPOS\tGroupID or CHR\tPOS\tREF\tALT\tGroupID");

			const std::string uuid = (n_tokens == 5) ? tokens[0] + "_" + tokens[1] + "_" + tokens[2] + "_" + tokens[3] : tokens[0] + "_" + tokens[1];
			const std::string groupid = (n_tokens == 5) ? tokens[4] : tokens[2];

			itG = site2grp.find(uuid);
			if (itG == site2grp.end()) {
				//Search for group index
				int grp_idx = -1;
				for (int g  = 0 ; g < rsquared_str.size() && grp_idx < 0; g ++) if (rsquared_str[g] == groupid) grp_idx = g;
				if (grp_idx < 0) {
					grp_idx = rsquared_str.size();
					rsquared_str.push_back(groupid);
				}
				//Add new site of interest
				site2grp.insert(std::pair < std::string, std::pair < int, bool > > (uuid, std::pair < int, bool > (grp_idx, false)));
			}
		}
	}
	if (n_fields_in_group_files == 0) vrb.error("Group file is not well formatted. Requested 3 or 5 columns for all sites: CHR\tPOS\tGroupID or CHR\tPOS\tREF\tALT\tGroupID");
	vrb.bullet("Validation GL Probs	>= " + stb.str(T));
	vrb.bullet("Validation Depth 	>= " + stb.str(D));
	vrb.bullet("#sites  = " + stb.str(site2grp.size()));
	vrb.bullet("#groups = " + stb.str(rsquared_str.size()));
	fd.close();
}

void call_set::setTargets(std::string fsamples) {
	vrb.title("Reading the subset of samples to consider in the analysis");
	use_subset_samples=true;
	std::string buffer;
	input_file fd (fsamples);
	if (fd.fail()) vrb.error("Cannot open the samples file [" + fsamples + "]");
	std::vector < std::string > tokens;
	// Map imputed-id -> truth-id. Used to detect duplicate imputed rows that
	// disagree on the truth-side alias.
	std::map < std::string, std::string > imputed_to_truth;

	while (getline(fd, buffer))
	{
		// Blank lines, whitespace-only lines and '#' comment lines are skipped.
		const std::string::size_type first = buffer.find_first_not_of(" \t\r");
		if (first == std::string::npos || buffer[first] == '#') continue;
		// Strip a CRLF terminator before splitting, so "ID \r" does not leave an empty second column.
		if (buffer.back() == '\r') buffer.pop_back();

		const int n_tok = stb.split(buffer, tokens);
		if (n_tok > 2) vrb.error("Too many columns in sample file (expected 1 or 2): " + buffer);

		const std::string & imputed_id = tokens[0];
		const std::string & truth_id   = (n_tok == 2) ? tokens[1] : tokens[0];

		auto ins = imputed_to_truth.insert({imputed_id, truth_id});
		if (ins.second)
		{
			subset_samples.push_back(imputed_id);
			subset_samples_truth.push_back(truth_id);
		}
		else if (ins.first->second != truth_id)
		{
			vrb.error("Sample [" + imputed_id + "] listed twice in --samples file with conflicting truth-side IDs [" + ins.first->second + "] and [" + truth_id + "]");
		}
		// else: duplicate row with consistent truth ID -- silently dedupe.
	}
	vrb.bullet("#samples  = " + stb.str(subset_samples.size()));
	fd.close();
	if (subset_samples.size()==0) vrb.error("No sample found in the samples file (--samples).");
}

call_set::~call_set() {
	for (auto & ev : evaluations) close_site_outputs(ev);
}

void class_stats::allocate(int n_samples, int n_genotype_slots, int n_bins, int P1, bool with_ci) {
	spl_errors.assign(n_genotype_slots, 0);
	spl_totals.assign(n_genotype_slots, 0);
	spl_val_totals.assign(n_genotype_slots, 0);
	spl_filtered.assign(n_samples, 0);
	spl_r2_ds.assign(n_samples, stats2D());
	spl_r2_gt.assign(n_samples, stats2D());

	bin_errors.assign(P1 * n_bins, 0);
	bin_totals.assign(P1 * n_bins, 0);
	bin_val_totals.assign(P1 * n_bins, 0);
	bin_filtered.assign(n_bins, 0);
	bin_r2_ds.assign(n_bins, stats2D());
	bin_r2_ds_ci.assign(with_ci ? n_bins : 0, stats2D_ci_by_y<3>());
	bin_r2_gt.assign(n_bins, stats2D());
	bin_freq.assign(n_bins, stats1D());

	cal_errors.assign(P1 * N_BIN_CAL, 0);
	cal_totals.assign(P1 * N_BIN_CAL, 0);
}

void class_stats::add_validation(int gpos, int bin, int truth, int P1) {
	spl_val_totals[gpos + truth]++;
	bin_val_totals[P1 * bin + truth]++;
}

void class_stats::add_comparison(int i, int gpos, int bin, int cal_bin, int truth, int esti, float ds, float maf, int P1) {
	const int is_error = (truth != esti);
	spl_errors[gpos + truth] += is_error;
	spl_totals[gpos + truth]++;
	bin_errors[P1 * bin + truth] += is_error;
	bin_totals[P1 * bin + truth]++;
	cal_errors[P1 * cal_bin + truth] += is_error;
	cal_totals[P1 * cal_bin + truth]++;
	bin_r2_ds[bin].push(ds, truth * 1.0f);
	if (!bin_r2_ds_ci.empty()) bin_r2_ds_ci[bin].push(ds, truth);
	bin_r2_gt[bin].push(esti * 1.0f, truth * 1.0f);
	bin_freq[bin].push(maf);
	spl_r2_ds[i].push(ds, truth * 1.0f);
	spl_r2_gt[i].push(esti * 1.0f, truth * 1.0f);
}

void class_stats::add_filtered(int i, int bin) {
	spl_filtered[i]++;
	bin_filtered[bin]++;
}

void site_writer::open(const std::string & filename, const std::string & mode, int nthreads, bcf_hdr_t * hdr_in, const std::string & _label) {
	label = _label;
	fp = hts_open(filename.c_str(), mode.c_str());
	if (!fp) vrb.error("Cannot create output file [" + filename + "]");
	if (nthreads > 1) hts_set_threads(fp, nthreads);
	hdr = bcf_hdr_dup(hdr_in);
	if (bcf_hdr_write(fp, hdr)) vrb.error("Failed to write " + label + " sites header to output file");
	// CSI index built while writing, saved by close()
	index = filename + ".csi";
	if (bcf_idx_init(fp, hdr, 14, index.c_str())) vrb.error("Cannot create the index [" + index + "]");
}

void site_writer::write(bcf1_t * line) {
	if (bcf_write(fp, hdr, line)) vrb.error("Failed to write the record output to file");
}

void site_writer::close() {
	if (!fp) return;
	const int ret_idx = bcf_idx_save(fp);
	const int ret = hts_close(fp);
	fp = nullptr;
	bcf_hdr_destroy(hdr);
	hdr = nullptr;
	if (ret_idx) vrb.error("Failed to write the index [" + index + "]");
	if (ret) vrb.error("Non zero status when closing VCF/BCF file descriptor [" + label + " sites]");
}

void sample_subset::clear() {
	for (int i = 0; i < n_esti; i++) free(esti_names[i]);
	for (int i = 0; i < n_truth; i++) free(truth_names[i]);
	free(esti_names); free(esti_imap);
	free(truth_names); free(truth_imap);
	esti_names = truth_names = nullptr;
	esti_imap = truth_imap = nullptr;
	n_esti = n_truth = 0;
}

record_buffers::~record_buffers() {
	free(truth); free(dp);
	free(esti_gt); free(esti_ds); free(esti_gp); free(esti_pl);
	free(af); free(itmp);
}


