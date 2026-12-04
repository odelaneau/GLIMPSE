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

std::map<std::string, int> mapPloidy = {
		{"1",1},
		{"2",2}
};

std::map<int, std::string> fploidy_to_msg = {
		{-2, "Mixed haploid/diploid samples in the region"},
		{1,"Only haploid samples in the region"},
		{2,"Only diploid samples in the region"}
};


// Returns a copy of the first record of fname within region (to be freed with bcf_destroy), or
// nullptr if the region holds none. It uses its own reader so that the main synced reader is
// never rewound: bcf_sr_seek(sr, NULL, 0) keeps the records the readers have already buffered,
// returns them first and then again when the region restarts.
static bcf1_t * first_record_in_region(const std::string & fname, const std::string & region)
{
	bcf_srs_t * sr = bcf_sr_init();
	sr->require_index = 1;
	bcf_sr_set_regions(sr, region.c_str(), 0);
	if (!bcf_sr_add_reader(sr, fname.c_str())) vrb.error("Failed to open file [" + fname + "]: " + std::string(bcf_sr_strerror(sr->errnum)));
	bcf1_t * line = bcf_sr_next_line(sr) ? bcf_dup(bcf_sr_get_line(sr, 0)) : nullptr;
	if (sr->errnum) vrb.error("Error reading [" + fname + "]: " + std::string(bcf_sr_strerror(sr->errnum)));
	bcf_sr_destroy(sr);
	return line;
}

void call_set::readData(std::vector < std::string > & ftruth, std::vector < std::string > & festimated, std::vector < std::string > & ffrequencies, std::vector < std::string > & region, bpo::variables_map& options, const std::vector < float > & gp_filters, const std::vector < std::string > & out_prefixes) {
	tac.clock();
	read_options opt;
	opt.af_tag = options["af-tag"].as<std::string>();
	opt.gt_validation = options.count("gt-val");
	opt.gt_target = options.count("gt-tar");
	opt.use_gp_filter = options.count("min-tar-gp");
	opt.use_alt_af = options.count("use-alt-af");
	opt.out_r2_per_site = options.count("out-r2-per-site");
	opt.out_rej_sites = options.count("out-rej-sites");
	opt.out_conc_sites = options.count("out-conc-sites");
	opt.out_disc_sites = options.count("out-disc-sites");
	opt.nthreads = options["threads"].as < int > ();
	opt.compression_level = options["compression-level"].as < int > ();
	fploidy=2;

	for (auto & ev : evaluations) close_site_outputs(ev);
	evaluations.clear();
	evaluations.resize(gp_filters.size());
	for (int t = 0 ; t < gp_filters.size() ; t ++)
	{
		evaluations[t].gp_filter = gp_filters[t];
		evaluations[t].out_prefix = out_prefixes[t];
	}

	// The BCF per-site outputs are written with the frequency file's header, so they can only hold
	// the records of a single --input line. The r2 text output covers every line.
	if ((opt.out_rej_sites || opt.out_conc_sites || opt.out_disc_sites) && ftruth.size() > 1)
		vrb.error("--out-rej-sites, --out-conc-sites and --out-disc-sites support a single --input line, but " + stb.str(ftruth.size()) + " were given. Run one --input line at a time to get these outputs.");

	for (int f = 0 ; f < ftruth.size() ; f ++)
	{
		vrb.title("Reading set of input files [" + stb.str(f+1) + "/" + stb.str(ftruth.size()) + "]");
		vrb.bullet("Truth       [" + ftruth[f] + "]");
		vrb.bullet("Estimates   [" + festimated[f] + "]");
		vrb.bullet("Frequencies [" + ffrequencies[f] + "]");
		vrb.bullet("Region      [" + region[f] + "]");

		bcf_srs_t * sr = bcf_sr_init();
		sr->collapse = COLLAPSE_NONE;
		sr->require_index = 1;
		if (opt.nthreads > 1) bcf_sr_set_threads(sr, opt.nthreads-1);
		bcf_sr_set_regions(sr, region[f].c_str(), 0);
		open_inputs(sr, {ftruth[f], festimated[f], ffrequencies[f]}, opt);

		bcf_hdr_t * hdr_truth, * hdr_estimated;
		bcf_hdr_t * hdr_f = sr->readers[2].header;
		if (f == 0)
		{
			select_samples(sr, ftruth[f], festimated[f], options.count("samples"));
			subset_headers(sr, hdr_truth, hdr_estimated, "Error occurred while subsetting samples");
			N = subset.n_esti;
			samples.clear();
			samples.reserve(N);
			for (int i=0; i<N;++i) samples.push_back(std::string(hdr_estimated->samples[i]));
			read_ploidy(hdr_estimated, festimated[f], region[f]);
			if (options.count("allele-counts") || options.count("ac-bins")) set_allele_count_bins(sr, ffrequencies[f], region[f], options);
			allocate_stats();

			assert(n_diploid+n_haploid==N);
			std::string pl1  = n_haploid!=1? "s" : "";
			std::string pl2  = n_diploid!=1? "s" : "";
			vrb.bullet("#overlapping samples = " + stb.str(n_diploid+n_haploid) + " ["  + stb.str(n_haploid) + " haploid" + pl1 + "/ " + stb.str(n_diploid) + " diploid"+ pl2 + "]");
			if (n_diploid > 0 && n_haploid > 0)
					vrb.error("Samples with mixed ploidy detected. In order to get a correct value of the concordance metrics it is necessary to split the study samples by ploidy before running GLIMPSE_concordance or use the --samples option.");
			ploidy= n_haploid >0 ? 1 : 2;
		}
		else subset_headers(sr, hdr_truth, hdr_estimated, "Error occurred while subsetting samples in [" + ftruth[f] + "] / [" + festimated[f] + "] (a sample present in the first input file is missing here)");

		GLs.assign(3*n_diploid + 2*n_haploid, 0.0f);
		GPs.assign(3*n_diploid + 2*n_haploid, 0.0f);
		DSs.assign(N, 0.0f);
		GTs.assign(N, 0);
		DPs.assign(N, 0);

		for (auto & ev : evaluations)
		{
			ev.summary = line_summary();
			open_site_outputs(ev, hdr_f, opt, f == 0);
		}
		line_sites sites;
		std::vector < site_outcome > outcome(evaluations.size());

		int nset;
		while ((nset = bcf_sr_next_line (sr)))
		{
			if (nset != 3) continue; // site missing from one of the files
			for (auto & o : outcome) o = site_outcome();
			bcf1_t * line_f = bcf_sr_get_line(sr, 2);
			const int line_type = bcf_get_variant_types(line_f);

			if (line_f->n_allele == 2 && ((line_type==VCF_SNP) || (line_type==VCF_INDEL)))
			{
				bcf1_t * line_t = bcf_sr_get_line(sr, 0);
				bcf1_t * line_e = bcf_sr_get_line(sr, 1);
				bcf_subset(hdr_truth,     line_t, subset.n_truth, subset.truth_imap);
				bcf_subset(hdr_estimated, line_e, subset.n_esti,  subset.esti_imap);

				float af = 0.0f;
				const bool has_af = read_frequency(hdr_f, line_f, opt.af_tag, af);
				const bool has_fields = read_site_fields(hdr_truth, line_t, hdr_estimated, line_e, opt);
				if (has_af && has_fields)
				{
					const bool flip = opt.use_alt_af? false : (af > 0.5f);
					const float maf = opt.use_alt_af? af : std::min(af, 1.0f - af);
					const int bin = site_bin(hdr_truth, line_t, maf);
					if (bin >= 0)
					{
						read_truth(opt.gt_validation, flip);
						read_estimates(opt, flip, sites);
						for (int e = 0 ; e < evaluations.size() ; e ++)
						{
							evaluate_site(evaluations[e], line_type, bin, maf, outcome[e]);
							if (opt.out_r2_per_site) write_site_r2(evaluations[e], hdr_f, line_f, line_e, maf);
							evaluations[e].r2_site.clear();
						}
					}
					else { for (auto & o : outcome) o.rejected = true; sites.n_no_bin++; }
				}
				else { for (auto & o : outcome) o.rejected = true; sites.n_unusable++; }

				for (int e = 0 ; e < evaluations.size() ; e ++)
				{
					line_summary & s = evaluations[e].summary;
					const long int n_compared = outcome[e].n_compared;
					s.n_sites_validated += n_compared > 0;
					s.n_sites_all_validated += n_compared == N;
					if (line_type==VCF_SNP && n_compared) s.n_sites_validated_class[VC_SNP]++;
					if (line_type==VCF_INDEL && n_compared) s.n_sites_validated_class[VC_INDEL]++;
				}
				sites.n_sites++;
			}
			else { for (auto & o : outcome) o.rejected = true; sites.n_not_biallelic++; }

			for (int e = 0 ; e < evaluations.size() ; e ++)
			{
				gp_evaluation & ev = evaluations[e];
				const site_outcome & o = outcome[e];
				if (opt.out_rej_sites && o.rejected) ev.rejected_sites.write(line_f);
				if (!o.rejected)
				{
					if (opt.out_conc_sites && o.n_discordant == 0 && o.n_concordant > 0) ev.concordant_sites.write(line_f);
					if (opt.out_disc_sites && o.n_discordant > 0) ev.discordant_sites.write(line_f);
				}
			}
		}
		//A nonzero errnum means the read loop stopped on a read failure, not a clean EOF.
		//Without this check a truncated/dropped (e.g. cloud-streamed) input would look like
		//the file simply ended, silently skewing the concordance statistics.
		if (sr->errnum) vrb.error("Error reading VCF/BCF mid-stream while reading inputs for region [" + region[f] + "]: " + std::string(bcf_sr_strerror(sr->errnum)) + ". One of the truth/estimated/frequency files may be incomplete or, if cloud-streamed, the read dropped.");
		bcf_hdr_destroy(hdr_truth);
		bcf_hdr_destroy(hdr_estimated);
		bcf_sr_destroy(sr);

		// A GP filter can leave no genotype: only an error when no filter leaves any
		bool any_validated = false;
		for (auto & ev : evaluations) any_validated = any_validated || ev.summary.n_sites_validated > 0;
		for (auto & ev : evaluations)
		{
			close_site_outputs(ev);
			ev.n_sites_validated += ev.summary.n_sites_validated;
			if (evaluations.size() > 1) vrb.title("Results with GP filter " + stb.str(ev.gp_filter) + " [" + stb.str(f+1) + "/" + stb.str(ftruth.size()) + "]");
			print_line_summary(ev, sites, opt, any_validated);
		}
	}
	for (auto & ev : evaluations) ev.r2_sites.reset();

	vrb.print("");
	for (auto & ev : evaluations)
	{
		const std::string filter = evaluations.size() > 1 ? " [GP filter " + stb.str(ev.gp_filter) + "]" : "";
		vrb.bullet("Total #variants" + filter + " = " + stb.str(ev.n_sites_validated));
	}

	if (L == 0) {
		unsigned int n_found_groups = 0;
		for (std::map < std::string, std::pair < int, bool > > :: iterator itG = site2grp.begin() ; itG != site2grp.end() ; ++ itG) n_found_groups += itG->second.second;
		vrb.bullet("Total #variants in groups found = " + stb.str(n_found_groups));
	}
}

// Adds the truth, imputed and frequency files to the reader, building missing indexes
void call_set::open_inputs(bcf_srs_t * sr, const std::array < std::string, 3 > & fnames, const read_options & opt)
{
	for (int reader_id=0; reader_id<3; ++reader_id)
	{
		if(!(bcf_sr_add_reader (sr, fnames[reader_id].c_str())))
		{
			if (sr->errnum != idx_load_failed) vrb.error("Failed to open file [" + fnames[reader_id] + "]: " + std::string(bcf_sr_strerror(sr->errnum)) + ". The file may be missing, malformed, or (if cloud-streamed) the read may have failed.");
			bcf_sr_remove_reader (sr, reader_id);
			int ret = bcf_index_build3(fnames[reader_id].c_str(), NULL, 14, opt.nthreads);

			if (ret != 0)
			{
				if (ret == -2)
					vrb.error("index: failed to open " + fnames[reader_id]);
				else if (ret == -3)
					vrb.error("index: " + fnames[reader_id] + " is in a format that cannot be usefully indexed");
				else
					vrb.error("index: failed to create index for + " + fnames[reader_id]);
			}
			if(!(bcf_sr_add_reader (sr, fnames[reader_id].c_str()))) vrb.error("Problem opening/creating index file for [" + fnames[reader_id] + "]: " + std::string(bcf_sr_strerror(sr->errnum)) + ". The file may be missing, malformed, or (if cloud-streamed) the read may have failed.");
			else vrb.bullet("Index file for [" + fnames[reader_id] + "] has been successfully created.\n");
		}
	}
}

// Imputed samples to compare, the validation sample of each (imputed_to_truth_col) and the
// name arrays for bcf_hdr_subset
void call_set::select_samples(bcf_srs_t * sr, const std::string & ftruth, const std::string & festimated, bool from_samples_file)
{
	std::unordered_set<std::string> truth_samples_names_set;
	std::unordered_set<std::string> esti_samples_names_set;
	bcf_hdr_t * hdr_t = sr->readers[0].header;
	bcf_hdr_t * hdr_e = sr->readers[1].header;
	for (int i = 0 ; i < bcf_hdr_nsamples(hdr_t) ; i ++) truth_samples_names_set.insert(hdr_t->samples[i]);
	for (int i = 0 ; i < bcf_hdr_nsamples(hdr_e) ; i ++) esti_samples_names_set.insert(hdr_e->samples[i]);

	// No --samples: take the imputed∩truth intersection 1:1 (truth ID == imputed ID for every row).
	if (!from_samples_file)
	{
		subset_samples.clear();
		subset_samples_truth.clear();
		for (int i = 0 ; i < bcf_hdr_nsamples(hdr_e) ; i ++)
		{
			const std::string esti_id = hdr_e->samples[i];
			if (truth_samples_names_set.count(esti_id))
			{
				subset_samples.push_back(esti_id);
				subset_samples_truth.push_back(esti_id);
			}
		}
	}

	// Filter rows whose imputed ID is missing from the imputed VCF or whose
	// (possibly aliased) truth ID is missing from the truth VCF.
	std::vector<std::string> kept_imputed, kept_truth;
	for (size_t i = 0; i < subset_samples.size(); i++)
	{
		const bool in_imputed = esti_samples_names_set.count(subset_samples[i]) > 0;
		const bool in_truth = truth_samples_names_set.count(subset_samples_truth[i]) > 0;
		if (in_imputed && in_truth)
		{
			kept_imputed.push_back(subset_samples[i]);
			kept_truth.push_back(subset_samples_truth[i]);
		}
		else if (!in_imputed) vrb.warning("Sample [" + subset_samples[i] + "] from --samples is not in the imputed file [" + festimated + "]; skipping it.");
		else vrb.warning("Validation sample [" + subset_samples_truth[i] + "] for imputed sample [" + subset_samples[i] + "] is not in the validation file [" + ftruth + "]; skipping it.");
	}
	subset_samples.swap(kept_imputed);
	subset_samples_truth.swap(kept_truth);
	if (subset_samples.empty()) vrb.error("No sample in common between datasets");

	subset.clear();
	// Imputed names: one per row, unique by construction
	subset.n_esti = subset_samples.size();
	subset.esti_names = (char**) malloc(subset.n_esti * sizeof(char*));
	for (int i = 0; i < subset.n_esti; i++) subset.esti_names[i] = strdup(subset_samples[i].c_str());

	// Truth names, unique, and the imputed -> truth column mapping
	std::unordered_map<std::string,int> truth_alias_to_col;
	imputed_to_truth_col.clear();
	imputed_to_truth_col.reserve(subset_samples_truth.size());
	for (size_t i = 0; i < subset_samples_truth.size(); i++)
	{
		const std::string & tid = subset_samples_truth[i];
		auto it = truth_alias_to_col.find(tid);
		if (it == truth_alias_to_col.end())
		{
			int col = (int) truth_alias_to_col.size();
			truth_alias_to_col[tid] = col;
			imputed_to_truth_col.push_back(col);
		}
		else imputed_to_truth_col.push_back(it->second);
	}
	subset.n_truth = (int) truth_alias_to_col.size();
	subset.truth_names = (char**) malloc(subset.n_truth * sizeof(char*));
	for (auto & kv : truth_alias_to_col) subset.truth_names[kv.second] = strdup(kv.first.c_str());

	subset.truth_imap = (int*) malloc(subset.n_truth * sizeof(int));
	subset.esti_imap  = (int*) malloc(subset.n_esti  * sizeof(int));
}

// Headers restricted to the selected samples
void call_set::subset_headers(bcf_srs_t * sr, bcf_hdr_t *& hdr_truth, bcf_hdr_t *& hdr_estimated, const std::string & error_message)
{
	hdr_truth     = bcf_hdr_subset(sr->readers[0].header, subset.n_truth, subset.truth_names, subset.truth_imap);
	hdr_estimated = bcf_hdr_subset(sr->readers[1].header, subset.n_esti,  subset.esti_names,  subset.esti_imap);
	if (!hdr_truth || !hdr_estimated
		|| bcf_hdr_nsamples(hdr_truth)     != subset.n_truth
		|| bcf_hdr_nsamples(hdr_estimated) != subset.n_esti)
		vrb.error(error_message);
}

// Ploidy of each sample, from FPLOIDY or, for mixed haploid/diploid files, from the first
// record of the region
void call_set::read_ploidy(bcf_hdr_t * hdr_estimated, const std::string & festimated, const std::string & region)
{
	bcf_hrec_t * header_record = bcf_hdr_get_hrec(hdr_estimated, BCF_HL_GEN, "FPLOIDY", NULL, NULL);
	if (header_record == NULL) vrb.warning("Cannot retrieve FPLOIDY flag in VCF header [" + festimated + "], used GLIMPSE version < 1.1.0? Assuming diploid genotypes [FPLOIDY=2].");
	else fploidy = atoi(header_record->value);
	if (fploidy_to_msg.find(fploidy) == fploidy_to_msg.end()) vrb.error("FPLOIDY out of bounds : " + stb.str(fploidy));
	vrb.bullet("FPLOIDY = "+ std::to_string(fploidy) + " [" + fploidy_to_msg[fploidy] + "]");

	ploidy_samples = std::vector<int> (N);
	ind2gpos = std::vector<int> (N);
	ploidy = std::abs(fploidy);
	n_haploid = 0;
	n_diploid = 0;
	if (fploidy > 0)
	{
		fploidy == 2 ? n_diploid = N: n_haploid = N;
		for (int i = 0 ; i < N ; i ++)
		{
			ploidy_samples[i] = fploidy;
			ind2gpos[i] = (fploidy+1)*i;
		}
		return;
	}

	bcf1_t * line = first_record_in_region(festimated, region);
	if (!line) vrb.error("No marker found in region [" + region + "] of the imputed file [" + festimated + "].");
	int * gt_fields = NULL;
	int n_gt_fields = 0;
	bcf_subset(hdr_estimated, line, subset.n_esti, subset.esti_imap);
	int ngt = bcf_get_genotypes(hdr_estimated, line, &gt_fields, &n_gt_fields);
	if (ngt <= 0) vrb.error("No FORMAT/GT in the first record of region [" + region + "] of the imputed file [" + festimated + "], which is needed to read the ploidy of each sample.");
	const int line_max_ploidy = ngt/N;
	assert(line_max_ploidy==ploidy); //we do not allow missing data
	for(int i = 0 ; i < N; ++i)
	{
		ind2gpos[i] = 3*n_diploid + 2*n_haploid;
		ploidy_samples[i] = 2 - (gt_fields[ploidy*i+1] == bcf_int32_vector_end);
		ploidy_samples[i] > 1? ++n_diploid : ++n_haploid;
	}
	bcf_destroy(line);
	if (n_diploid == 0 && n_haploid == 0) vrb.error("No samples found.");
	free(gt_fields);
}

// --allele-counts / --ac-bins: allele count bins to AF bins, using INFO/AN of the first record
// of the frequency file
void call_set::set_allele_count_bins(bcf_srs_t * sr, const std::string & ffrequencies, const std::string & region, const bpo::variables_map & options)
{
	std::vector<int> ac_bin = {4,16,80,400,1000,2000,5000,10000,20000,50000,100000,200000,500000,1000000,2000000,5000000,10000000,20000000,50000000,100000000};
	if (options.count("ac-bins")) ac_bin = options["ac-bins"].as < std::vector < int > > ();

	bcf1_t * line = first_record_in_region(ffrequencies, region);
	if (!line) vrb.error("No record found in region [" + region + "] of the frequency file [" + ffrequencies + "], which is needed to read INFO/AN for --allele-counts/--ac-bins.");
	int *itmp=NULL, mitmp=0, tret=0;
	tret = bcf_get_info_int32(sr->readers[2].header, line, "AN", &itmp, &mitmp);
	bcf_destroy(line);
	if ( tret==1 && itmp[0] > 0)
	{
		int AN = itmp[0] / ploidy;
		double delta = 0.5/itmp[0];
		bins.clear();
		bins.push_back(0);
		for (int k=0; k<ac_bin.size() && ac_bin[k] <= AN;++k)
		{
			bins.push_back(ac_bin[k]*1.0/itmp[0]+delta);
		}
		if (0.5 - bins.back() >= 0.1) bins.push_back(0.5+delta);
		else bins.back()=0.5+delta;

		L=bins.size()-1;
	} else vrb.error("ERROR reading AN field required for --allele-counts option");
	if (itmp) free(itmp);
}

void call_set::allocate_stats()
{
	const int n_bins = L > 0 ? L : rsquared_str.size();
	for (auto & ev : evaluations)
		for (auto & s : ev.stats) s.allocate(N, 3*n_diploid + 2*n_haploid, n_bins, ploidy + 1);
}

// AF of the site from --af-tag, or else INFO/AC / INFO/AN. False if none is there.
bool call_set::read_frequency(bcf_hdr_t * hdr_f, bcf1_t * line_f, const std::string & af_tag, float & af)
{
	if (bcf_get_info_float(hdr_f, line_f, af_tag.c_str(), &buf.af, &buf.n_af_arr) == 1)
	{
		af = buf.af[0];
		return true;
	}
	int AC = -1, AN = 0;
	if (bcf_get_info_int32(hdr_f, line_f, "AN", &buf.itmp, &buf.n_itmp_arr) == 1)
	{
		AN = buf.itmp[0];
		if (bcf_get_info_int32(hdr_f, line_f, "AC", &buf.itmp, &buf.n_itmp_arr) > 0)
			AC = buf.itmp[0];
	}
	if (AN > 0 && AC >= 0)
	{
		af = (double) AC / AN;
		return true;
	}
	return false;
}

// AF bin of the site, or its group with --groups; -1 if none
int call_set::site_bin(bcf_hdr_t * hdr_truth, bcf1_t * line_t, float maf)
{
	if (L > 0) return getFrequencyBin(maf);

	std::string chr = std::string(bcf_hdr_id2name(hdr_truth, line_t->rid));
	int pos = line_t->pos + 1;
	std::string ref = line_t->d.allele[0];
	std::string alt = line_t->d.allele[1];
	std::string uuid = n_fields_in_group_files == 5 ? chr + "_" + stb.str(pos) + "_" + ref + "_" + alt : chr + "_" + stb.str(pos);
	auto itG = site2grp.find(uuid);
	if (itG == site2grp.end()) return -1;
	itG->second.second = true;
	return itG->second.first;
}

// Reads the FORMAT fields of the site. False if one is missing or has too few values.
bool call_set::read_site_fields(bcf_hdr_t * hdr_truth, bcf1_t * line_t, bcf_hdr_t * hdr_estimated, bcf1_t * line_e, const read_options & opt)
{
	const int ploidyP1 = ploidy + 1;
	const int n_true_samples = subset.n_truth;
	const int n_esti_samples = subset.n_esti;

	int npl_t;
	if (opt.gt_validation) npl_t = bcf_get_genotypes(hdr_truth, line_t, &buf.truth, &buf.n_truth_arr);
	else npl_t = bcf_get_format_int32(hdr_truth, line_t, "PL", &buf.truth, &buf.n_truth_arr);
	const int ndp_t = bcf_get_format_int32(hdr_truth, line_t, "DP", &buf.dp, &buf.n_dp_arr);

	const int ngt_e = bcf_get_genotypes(hdr_estimated, line_e, &buf.esti_gt, &buf.n_esti_gt_arr);
	const int nds_e = bcf_get_format_float(hdr_estimated, line_e, "DS", &buf.esti_ds, &buf.n_esti_ds_arr);
	int ngp_e;
	if (opt.gt_target && opt.use_gp_filter)
	{
		// target PL, turned into GPs (normalised likelihoods) in read_estimates
		ngp_e = bcf_get_format_int32(hdr_estimated, line_e, "PL", &buf.esti_pl, &buf.n_esti_pl_arr);
		if (ngp_e <= 0 && ngp_e != -3)
			vrb.error("Cannot read PL field from the target required for --min-tar-gp. Check your files or remove --min-tar-gp option to just use the GT field.");
	}
	else ngp_e = bcf_get_format_float(hdr_estimated, line_e, "GP", &buf.esti_gp, &buf.n_esti_gp_arr);

	// values per sample (<= 0 if the field is missing)
	buf.n_truth = npl_t / n_true_samples;
	buf.n_esti_gt = ngt_e / n_esti_samples;
	buf.n_esti_gp = ngp_e / n_esti_samples;

	// htslib returns a negative count when a field is missing (-1 % 1, -2 % 2, -3 % 1 and -3 % 3
	// are all 0), so each count must be positive, and each sample's values must cover the
	// indices read below: GT up to [ploidy-1], PL and GP up to [ploidy].
	const bool truth_ok = npl_t > 0 && npl_t % n_true_samples == 0 && npl_t / n_true_samples >= (opt.gt_validation ? ploidy : ploidyP1);
	const bool esti_ok = ngt_e > 0 && ngt_e % n_esti_samples == 0 && ngt_e / n_esti_samples >= ploidy
			&& (opt.gt_target || (nds_e == n_esti_samples && ngp_e > 0 && ngp_e % n_esti_samples == 0 && ngp_e / n_esti_samples >= ploidyP1));
	const bool dp_ok = ndp_t == n_true_samples || D == 0;
	return truth_ok && esti_ok && dp_ok;
}

// Validation GLs (0/1 with --gt-val, -1 if missing) and DP for each imputed sample.
// DP is only read with --min-val-dp > 0, and read_site_fields checks it is there.
void call_set::read_truth(bool gt_validation, bool flip)
{
	const int * pl = buf.truth;
	for(int i = 0 ; i < N ; i ++)
	{
		// imputed samples can share a validation sample (--samples)
		const int t_col = imputed_to_truth_col[i];
		const int index = buf.n_truth*t_col;
		const int gpos=ind2gpos[i];

		if (gt_validation)
		{
			const int pgt = (ploidy_samples[i]>1);
			if ( (pl[index+0]==bcf_gt_missing || pl[index+pgt]==bcf_gt_missing)
				|| (pl[index+0]==bcf_int32_vector_end || pl[index+pgt]==bcf_int32_vector_end))
			{
				GLs[gpos+0] = -1.0f;
				GLs[gpos+1] = -1.0f;
				GLs[gpos+pgt] = -1.0f;
			}
			else
			{
				int gt = (bcf_gt_allele(pl[index+0])==1);
				if (ploidy_samples[i]>1) gt += (bcf_gt_allele(pl[index+1])==1);
				GLs[gpos+0] = (gt == 0);
				GLs[gpos+1] = (gt == 1);
				GLs[gpos+ploidy] = gt == ploidy;
			}
		}
		else
		{
			if ( (pl[index+0]==bcf_int32_missing || pl[index+1]==bcf_int32_missing || pl[index+ploidy]==bcf_int32_missing)
					|| (pl[index+0]==bcf_int32_vector_end || pl[index+1]==bcf_int32_vector_end || pl[index+ploidy]==bcf_int32_vector_end)
					|| (pl[index+0]<0) || (pl[index+1]<0) || (pl[index+ploidy]<0))
			{
				GLs[gpos+0] = -1.0f;
				GLs[gpos+1] = -1.0f;
				GLs[gpos+ploidy] = -1.0f;
			}
			else
			{
				GLs[gpos+0] = unphred[std::min(pl[index+0],255)];
				GLs[gpos+1] = unphred[std::min(pl[index+1],255)];
				GLs[gpos+ploidy] = unphred[std::min(pl[index+ploidy],255)];
			}
		}
		DPs[i] = D > 0 ? buf.dp[t_col] : 0;
		if (flip) std::swap(GLs[gpos+ploidy], GLs[gpos+0]);
	}
}

// Imputed GT, GP and DS of each sample (-1 if missing). With --gt-tar they come from GT, or
// from the target PL with --min-tar-gp.
void call_set::read_estimates(const read_options & opt, bool flip, line_sites & sites)
{
	const int ploidyP1 = ploidy + 1;
	const int * gt_arr = buf.esti_gt;
	const int * pl_arr = buf.esti_pl;
	const float * gp_arr = buf.esti_gp;
	const int n_gp = buf.n_esti_gp;
	for(int i = 0 ; i < N ; i ++)
	{
		const int gpos=ind2gpos[i];
		const int pgt = (ploidy_samples[i]>1);
		const int index = buf.n_esti_gt*i;

		if ( (gt_arr[index+0]==bcf_gt_missing || gt_arr[index+pgt]==bcf_gt_missing)
			|| (gt_arr[index+0]==bcf_int32_vector_end || gt_arr[index+pgt]==bcf_int32_vector_end))
		{
			GTs[i] = -1;
			GPs[gpos+0] = -1;
			GPs[gpos+1] = -1;
			GPs[gpos+ploidy] = -1;
			DSs[i] = -1;
			continue;
		}

		int gt = (bcf_gt_allele(gt_arr[index+0])==1);
		if (ploidy_samples[i]>1) gt += (bcf_gt_allele(gt_arr[index+1])==1);
		GTs[i] = gt;

		if (opt.gt_target && opt.use_gp_filter)
		{
			// A target record without FORMAT/PL (count -3) or with too few values per sample.
			if ( n_gp < ploidyP1
					|| (pl_arr[n_gp*i+0]==bcf_int32_missing || pl_arr[n_gp*i+1]==bcf_int32_missing || pl_arr[n_gp*i+ploidy]==bcf_int32_missing)
					|| (pl_arr[n_gp*i+0]==bcf_int32_vector_end || pl_arr[n_gp*i+1]==bcf_int32_vector_end || pl_arr[n_gp*i+ploidy]==bcf_int32_vector_end)
					|| (pl_arr[n_gp*i+0]<0) || (pl_arr[n_gp*i+1]<0) || (pl_arr[n_gp*i+ploidy]<0))
			{
				GPs[gpos+0]=GPs[gpos+1]=GPs[gpos+ploidy]=DSs[i]=-1;
			}
			else
			{
				const float gl0 = unphred[std::min(pl_arr[n_gp*i+0],255)];
				const float gl1 = unphred[std::min(pl_arr[n_gp*i+1],255)];
				const float gl2 = ploidy > 1 ? unphred[std::min(pl_arr[n_gp*i+2],255)] : 0;
				const float sum = gl0 + gl1 + gl2;
				if (sum<=0) vrb.error("Error reading PL field in target");
				GPs[gpos+0] = gl0 / sum;
				GPs[gpos+1] = gl1 / sum;
				if (ploidy > 1) GPs[gpos+2] = gl2 / sum;
				DSs[i] = ploidy > 1 ? 2*GPs[gpos+2]+GPs[gpos+1] : GPs[gpos+1];
			}
		}
		else if (opt.gt_target)
		{
			DSs[i] = GTs[i];
			GPs[gpos+0] = (GTs[i] == 0);
			GPs[gpos+1] = (GTs[i] == 1);
			GPs[gpos+ploidy] = (GTs[i] == ploidy);
		}
		else if (std::isnan(gp_arr[n_gp*i+0]) || std::isnan(gp_arr[n_gp*i+1]) || std::isnan(gp_arr[n_gp*i+ploidy]))
		{
			if (!sites.nan_reported)
			{
				vrb.warning("Found NAN values in the imputed data. Skipping site. Please check you files. This message is printed only once.");
				sites.nan_reported = true;
			}
			GPs[gpos+0]=GPs[gpos+1]=GPs[gpos+ploidy]=DSs[i]=-1;
		}
		else
		{
			DSs[i] = buf.esti_ds[i];
			GPs[gpos+0] = gp_arr[n_gp*i+0];
			GPs[gpos+1] = gp_arr[n_gp*i+1];
			GPs[gpos+ploidy] = gp_arr[n_gp*i+ploidy];
		}
		if (flip)
		{
			std::swap(GPs[gpos+ploidy], GPs[gpos+0]);
			DSs[i] = ((float) ploidy) - DSs[i];
			GTs[i] = ploidy - GTs[i];
		}
	}
}

// Compares the validation and imputed genotypes of a site for one GP filter
void call_set::evaluate_site(gp_evaluation & ev, int line_type, int bin, float maf, site_outcome & outcome)
{
	const int P1 = ploidy + 1;
	const int cls = line_type == VCF_SNP ? VC_SNP : VC_INDEL;
	class_stats & all = ev.stats[VC_ALL];
	class_stats & by_class = ev.stats[cls];
	line_summary & s = ev.summary;

	for (int i = 0 ; i < N ; i ++)
	{
		const int gpos=ind2gpos[i];
		const int truth = getTruth(GLs[gpos+0], GLs[gpos+1], GLs[gpos+ploidy], DPs[i], ploidy_samples[i]);
		if (truth < 0)
		{
			outcome.rejected = true;
			s.truth_rejected[truth >= -5 ? -truth : 1]++;
			continue;
		}
		all.add_validation(gpos, bin, truth, P1);
		by_class.add_validation(gpos, bin, truth, P1);

		const int esti = getMostLikely(GPs[gpos+0], GPs[gpos+1], GPs[gpos+ploidy], DSs[i], ploidy_samples[i], ev.gp_filter);
		if (esti < 0)
		{
			outcome.rejected = true;
			s.esti_rejected[esti >= -4 ? -esti : 1]++;
			if (esti == -4)
			{
				all.add_filtered(i, bin);
				by_class.add_filtered(i, bin);
			}
			continue;
		}

		const int cal_bin = getCalibrationBin(GPs[gpos+0], GPs[gpos+1], GPs[gpos+ploidy]);
		const int is_error = (truth != esti);
		outcome.n_concordant += !is_error;
		outcome.n_discordant += is_error;
		outcome.n_compared++;
		s.n_errors[VC_ALL] += is_error;
		s.n_compared[VC_ALL]++;
		s.n_errors[cls] += is_error;
		s.n_compared[cls]++;
		all.add_comparison(i, gpos, bin, cal_bin, truth, esti, DSs[i], maf, P1);
		by_class.add_comparison(i, gpos, bin, cal_bin, truth, esti, DSs[i], maf, P1);
		ev.r2_site.push(DSs[i], truth*1.0f);
	}
}

// --out-r2-per-site line
void call_set::write_site_r2(gp_evaluation & ev, bcf_hdr_t * hdr_f, bcf1_t * line_f, bcf1_t * line_e, float maf)
{
	float min_all_freq = -1.0;
	int AC = -1, AN = 0;
	if (bcf_get_info_int32(hdr_f, line_f, "AN", &buf.itmp, &buf.n_itmp_arr) == 1)
	{
		AN = buf.itmp[0];
		if (bcf_get_info_int32(hdr_f, line_f, "AC", &buf.itmp, &buf.n_itmp_arr) > 0)
			AC = buf.itmp[0];
		if ( AN>0 && AC>=0 ) min_all_freq = (float) AC / AN;
	}
	std::string smin_all_freq = min_all_freq >= 0 ? stb.str(std::min(min_all_freq, 1.0f - min_all_freq),6) : "NA";
	// NA when the validation genotypes do not vary (r2 cannot be measured), 0 when only the dosages do not
	const std::string r2 = ev.r2_site.sdNAy() ? "NA" : stb.str(std::pow(ev.r2_site.corrXY(),2),6);
	*ev.r2_sites << std::string(bcf_hdr_id2name(hdr_f, line_f->rid)) + "\t" + stb.str(line_f->pos + 1) + "\t" + std::string(line_f->d.id) + "\t" + std::string(line_e->d.id) + "\t" + std::string(line_f->d.allele[0]) + "\t" + std::string(line_f->d.allele[1]) + "\t" + smin_all_freq + "\t" + stb.str(maf,6) + "\t" + r2 + "\n";
}

// Per-site outputs: the BCFs for each --input line, the r2 file once for all of them
void call_set::open_site_outputs(gp_evaluation & ev, bcf_hdr_t * hdr_f, const read_options & opt, bool first_line)
{
	if (opt.out_r2_per_site && first_line)
	{
		ev.r2_sites.reset(new output_file(ev.out_prefix + "_r2_sites.txt.gz"));
		if (ev.r2_sites->fail()) vrb.error("Cannot create output file [" + ev.out_prefix + "_r2_sites.txt.gz]");
		*ev.r2_sites << "chr\tpos\trsid\told_rsid\tallele1\tallele2\tmaf\tinfo\tds_r2\n";
	}
	const std::string mode = "wb" + std::to_string(opt.compression_level);
	if (opt.out_rej_sites) ev.rejected_sites.open(ev.out_prefix + "_rej_sites.bcf", mode, opt.nthreads, hdr_f, "rejected");
	if (opt.out_conc_sites) ev.concordant_sites.open(ev.out_prefix + "_conc_sites.bcf", mode, opt.nthreads, hdr_f, "concordant");
	if (opt.out_disc_sites) ev.discordant_sites.open(ev.out_prefix + "_disc_sites.bcf", mode, opt.nthreads, hdr_f, "discordant");
}

void call_set::close_site_outputs(gp_evaluation & ev)
{
	ev.rejected_sites.close();
	ev.concordant_sites.close();
	ev.discordant_sites.close();
}

void call_set::print_line_summary(const gp_evaluation & ev, const line_sites & sites, const read_options & opt, bool any_validated)
{
	const line_summary & s = ev.summary;
	if (sites.n_no_bin > 0) vrb.bullet("#variants discarded as no associated bin can be set (e.g. AF<=0 or AF>1 or no group) = " + stb.str(sites.n_no_bin));
	if (sites.n_sites==0) vrb.error("No variant found in the intersection of files. Files are probably not aligned correctly. Please verify that chromosome names and regions are matching for the imputed, validation and allele frequency file.");
	const std::string esti_fields = !opt.gt_target ? "FORMAT/GT, FORMAT/DS and FORMAT/GP fields" : (opt.use_gp_filter ? "FORMAT/GT and FORMAT/PL fields (PL for --min-tar-gp)" : "FORMAT/GT field");
	if (s.n_sites_validated==0 && !any_validated) vrb.error("No usable validation variant has been found in the intersection of files. Verify that the validation file has FORMAT/PL (FORMAT/GT with --gt-val) and FORMAT/DP fields defined, the imputed file has " + esti_fields + " defined in the same region and the allele frequency file has the INFO/AF (or --af-tag) field defined at every marker, and that the validation and imputed genotypes have the same ploidy.");

	const unsigned long int nval = s.n_sites_validated;
	const unsigned long int nval_snps = s.n_sites_validated_class[VC_SNP];
	const unsigned long int nval_indels = s.n_sites_validated_class[VC_INDEL];
	vrb.print("");
	vrb.bullet("#variants in the overlap (biallelic SNPs and indels) = " + stb.str(sites.n_sites));
	vrb.bullet("#variants with all genotypes in the validation data = " + stb.str(s.n_sites_all_validated));
	if (nval == 0) vrb.warning("No imputed genotype passes --min-tar-gp " + stb.str(ev.gp_filter) + " in this file.");
	const std::string ps = nval ? stb.str(nval_snps*100.0f/nval) : "-";
	const std::string pi = nval ? stb.str(nval_indels*100.0f/nval) : "-";
	vrb.bullet("#variants with at least one genotype in the validation data = " + stb.str(nval) + " [SNPs = " + stb.str(nval_snps) + " (" + ps + "%), indels = " + stb.str(nval_indels)  + " (" + pi + "%)]");

	const unsigned long int ngeno_all = s.n_compared[VC_ALL];
	const unsigned long int ngeno_snps = s.n_compared[VC_SNP];
	const unsigned long int ngeno_indels = s.n_compared[VC_INDEL];
	std::string ra,rs,ri;
	rs = ngeno_all?stb.str(ngeno_snps*100.0f/ngeno_all):"-";
	ri = ngeno_all?stb.str(ngeno_indels*100.0f/ngeno_all):"-";
	vrb.bullet("#genotypes used in validation = " + stb.str(ngeno_all) + " [#SNPs = " + stb.str(ngeno_snps) + " (" + rs + "%), indels = " + stb.str(ngeno_indels)  + " (" + ri + "%)]");

	vrb.print("");
	vrb.bullet("Statistics on discarded true genoypes:");
	vrb.print("     #FORMAT/DP missing: " + stb.str(s.truth_rejected[5]));
	vrb.print("     #FORMAT/DP < min-val-dp: " + stb.str(s.truth_rejected[2]));
	if (opt.gt_validation)
	{
		vrb.print("     #Missing/malformatted GTs: " + stb.str(s.truth_rejected[3]));
	}
	else
	{
		vrb.print("     #Missing/malformatted PLs: " + stb.str(s.truth_rejected[3]));
		vrb.print("     #Max(GLs) < min-val-gl: " + stb.str(s.truth_rejected[4]));
		vrb.print("     #Other (e.g. PLs have the same value): " + stb.str(s.truth_rejected[1]));
	}

	vrb.print("");
	vrb.bullet("Statistics on discarded dosages / genotype probabilities:");
	vrb.print("     #Missing/malformatted DSs: " + stb.str(s.esti_rejected[2]));
	if (opt.gt_target) vrb.print("     #Missing/malformatted GTs: " + stb.str(s.esti_rejected[3]));
	else vrb.print("     #Missing/malformatted GPs: " + stb.str(s.esti_rejected[3]));
	vrb.print("     #Filtered target GPs [gp_filter: " + stb.str(ev.gp_filter) + "]: " + stb.str(s.esti_rejected[4]));
	vrb.print("     #Other (e.g. no unique best-guess genotype): " + stb.str(s.esti_rejected[1]));

	vrb.print("");
	ra = ngeno_all?stb.str(s.n_errors[VC_ALL]*100.0f/ngeno_all):"-";
	rs = ngeno_snps?stb.str(s.n_errors[VC_SNP]*100.0f/ngeno_snps):"-";
	ri = ngeno_indels?stb.str(s.n_errors[VC_INDEL]*100.0f/ngeno_indels):"-";

	vrb.bullet("Error rate in this file = " + ra + "% [SNPs = " + rs + "%, indels = " + ri + "%)]");
}
