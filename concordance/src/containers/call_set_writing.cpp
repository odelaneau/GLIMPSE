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

// Order of the tables in each file
static const std::array < std::pair < variant_class, std::string >, 3 > table_classes = {{
	{VC_SNP, "SNPs"}, {VC_INDEL, "indels"}, {VC_ALL, "Variants: SNPs + indels"}
}};
static const std::array < std::string, N_VARIANT_CLASSES > class_code = {"V", "S", "I"};

// r of a table cell, 0 when undefined (empty, a single genotype, or no variation)
template <class S>
static double corr(const S & s) {
	return s.defined() ? s.r() : 0.0;
}

// 95% interval of r2 as two columns, nan when it cannot be computed
static void write_r2_interval(std::ostream & fd, const class_stats & s, int b) {
	if (s.bin_r2_ds_ci.empty()) return;	// without --out-r2-ci
	const auto [lo, hi] = s.bin_r2_ds_ci[b].r2_interval(0.95);
	fd << " " << lo << " " << hi;
}

static double rounded_r2(double r) {
	return std::round(r * r * 1000000.0)/1000000.0;
}

void call_set::writeData(const gp_evaluation & ev) {
	vrb.title("Writting output files");
	const std::string & fout = ev.out_prefix;
	const class_stats & all = ev.stats[VC_ALL];

	// [1] Concordance per sample
	vrb.bullet("Concordance per sample: [" + fout + ".error.spl.txt.gz]");
	output_file fd1 (fout + ".error.spl.txt.gz");
	if (fd1.fail()) vrb.error("Cannot create output file [" + fout + ".error.spl.txt.gz]");
	for (auto & c : table_classes) write_sample_table(fd1, ev.stats[c.first], c.second, "GCs" + class_code[c.first]);
	fd1.close();

	// [2] Concordance per bin
	fd1.open(fout + ".error.grp.txt.gz");
	if (fd1.fail()) vrb.error("Cannot create output file [" + fout + ".error.grp.txt.gz]");
	if (L > 0)
	{
		vrb.bullet("Concordance by frequency bin: [" + fout + ".error.grp.txt.gz]");
		for (auto & c : table_classes) write_bin_table(fd1, ev.stats[c.first], c.second, "GCs" + class_code[c.first] + "AF");
	}
	else
	{
		const int P1 = ploidy + 1;
		vrb.bullet("Concordance by group: [" + fout + ".error.grp.txt.gz]");
		fd1<<"#Genotype concordance by group bin (Variants: SNPs + indels)\n";
		for (int b = 0 ; b < rsquared_str.size() ; b++)
		{
			fd1 << b << " " << rsquared_str[b] << " " << all.bin_freq[b].size() << " " << all.bin_freq[b].mean();
			for (int g = 0 ; g < P1 ; g++) fd1 << " " << all.bin_errors[P1*b+g] << " " << all.bin_totals[P1*b+g];
			for (int g = 0 ; g < P1 ; g++) fd1 << " " << (all.bin_totals[P1*b+g] ? all.bin_errors[P1*b+g] * 100.0 / all.bin_totals[P1*b+g] : 0.0);
			fd1 << std::endl;
		}
	}
	fd1.close();

	// [3] Calibration
	vrb.bullet("Concordance per calibration bin: [" + fout + ".error.cal.txt.gz]");
	fd1.open(fout + ".error.cal.txt.gz");
	if (fd1.fail()) vrb.error("Cannot create output file [" + fout + ".error.cal.txt.gz]");
	for (auto & c : table_classes) write_calibration_table(fd1, ev.stats[c.first], c.second, "GCs" + class_code[c.first] + "C");
	fd1.close();

	// [4] Rsquare per bin
	output_file fd4 (fout + ".rsquare.grp.txt.gz");
	if (fd4.fail()) vrb.error("Cannot create output file [" + fout + ".rsquare.grp.txt.gz]");
	if (L > 0)
	{
		vrb.bullet("Rsquare per frequency bin: [" + fout + ".rsquare.grp.txt.gz" + "]");
		for (int b = 0 ; b < L ; b++) {
			double rsq_gt = corr(all.bin_r2_gt[b]);
			double rsq_ds = corr(all.bin_r2_ds[b]);
			fd4 << b << " " << all.bin_freq[b].size() << " " << all.bin_freq[b].mean();
			fd4 << " " << rsq_gt*rsq_gt << " " << rsq_ds*rsq_ds;
			write_r2_interval(fd4, all, b);
			fd4 << std::endl;
		}
	} else {
		vrb.bullet("Rsquare per frequency bin: [" + fout + ".rsquare.grp.txt.gz " + "]");
		for (int b = 0 ; b < rsquared_str.size() ; b++)
		{
			double rsq_gt = all.bin_r2_gt[b].r();	// NaN when undefined
			double rsq_ds = all.bin_r2_ds[b].r();

			fd4 << rsquared_str[b] << " " << all.bin_freq[b].size() << " " << all.bin_freq[b].mean();
			fd4 << " " << rsq_gt*rsq_gt << " " << rsq_ds*rsq_ds;
			write_r2_interval(fd4, all, b);
			fd4 << std::endl;
		}
	}
	fd4.close();

	// [5] Rsquare per sample
	output_file fd5 (fout + ".rsquare.spl.txt.gz");
	if (fd5.fail()) vrb.error("Cannot create output file [" + fout + ".rsquare.spl.txt.gz]");
	vrb.bullet("Rsquare per sample: [" + fout + ".rsquare.spl.txt.gz" + "]");
	for (int i = 0 ; i < N ; i++)
	{
		double rsq_gt = corr(all.spl_r2_gt[i]);
		double rsq_ds = corr(all.spl_r2_ds[i]);
		fd5 << samples[i] << " " << rsq_gt*rsq_gt << " " << rsq_ds*rsq_ds << std::endl;
	}
	fd5.close();
}

// Concordance per sample, for one variant class
void call_set::write_sample_table(output_file & fd, const class_stats & s, const std::string & title, const std::string & label)
{
	fd << "#Genotype concordance by sample (" << title << ")\n";
	fd << "#" << label << " ";
	if (ploidy > 1) fd << "id sample_name #val_gt_RR #val_gt_RA #val_gt_AA #filtered_gp RR_hom_matches RA_het_matches AA_hom_matches RR_hom_mismatches RA_het_mismatches AA_hom_mismatches RR_hom_mismatches_rate_percent RA_het_mismatches_rate_percent AA_hom_mismatches_rate_percent non_reference_discordance_rate_percent best_gt_rsquared imputed_ds_rsquared\n";
	else fd << "id sample_name #val_gt_R #val_gt_A #filtered_gp R_matches A_matches R_mismatches A_mismatches R_mismatches_rate_percent A_mismatches_rate_percent non_reference_discordance_rate_percent best_gt_rsquared imputed_ds_rsquared\n";

	const int P1 = ploidy + 1;
	for (int i = 0 ; i < N ; i++)
	{
		const int gpos = ind2gpos[i];

		//nrd rate
		unsigned long nrd_mm = s.spl_errors[gpos+0];
		unsigned long nrd_m = 0;
		for (int p=1; p<= ploidy; ++p)
		{
			nrd_mm += s.spl_errors[gpos+p];
			nrd_m += (s.spl_totals[gpos+p] - s.spl_errors[gpos+p]);
		}
		const double nrd = (nrd_m+nrd_mm) > 0 ? nrd_mm*100.0/(nrd_m+nrd_mm) : 0.0;

		fd << label << " " << stb.str(i) << " " << samples[i] << " ";
		for (int g = 0 ; g < P1 ; g++) fd << s.spl_val_totals[gpos+g] << " ";
		fd << s.spl_filtered[i] << " ";
		for (int g = 0 ; g < P1 ; g++) fd << (s.spl_totals[gpos+g] - s.spl_errors[gpos+g]) << " ";
		for (int g = 0 ; g < P1 ; g++) fd << s.spl_errors[gpos+g] << " ";
		for (int g = 0 ; g < P1 ; g++)
		{
			const double rate = s.spl_totals[gpos+g] > 0 ? s.spl_errors[gpos+g] * 100.0 / s.spl_totals[gpos+g] : 0;
			fd << std::setprecision(3) << std::fixed << rate << " ";
		}
		fd << std::setprecision(3) << std::fixed << std::round(nrd * 1000000.0)/1000000.0 << " ";
		fd << std::setprecision(6) << std::fixed << rounded_r2(corr(s.spl_r2_gt[i])) << " ";
		fd << std::setprecision(6) << std::fixed << rounded_r2(corr(s.spl_r2_ds[i]));
		fd << std::endl;
	}
}

// Concordance per AF bin, for one variant class
void call_set::write_bin_table(output_file & fd, const class_stats & s, const std::string & title, const std::string & label)
{
	fd << "#Genotype concordance by allele frequency bin (" << title << ")\n";
	fd << "#" << label << " ";
	if (ploidy > 1) fd << "id n_genotypes mean_AF #val_gt_RR #val_gt_RA #val_gt_AA #filtered_gp RR_hom_matches RA_het_matches AA_hom_matches RR_hom_mismatches RA_het_mismatches AA_hom_mismatches RR_hom_mismatches_rate_percent RA_het_mismatches_rate_percent AA_hom_mismatches_rate_percent best_gt_rsquared imputed_ds_rsquared" << (s.bin_r2_ds_ci.empty() ? "" : " imputed_ds_rsquared_lower imputed_ds_rsquared_upper") << "\n";
	else fd << "id n_genotypes mean_AF #val_gt_R #val_gt_A #filtered_gp R_matches A_matches R_mismatches A_mismatches R_mismatches_rate_percent A_mismatches_rate_percent best_gt_rsquared imputed_ds_rsquared" << (s.bin_r2_ds_ci.empty() ? "" : " imputed_ds_rsquared_lower imputed_ds_rsquared_upper") << "\n";

	const int P1 = ploidy + 1;
	for (int b = 0 ; b < L ; b++)
	{
		fd << label << " " << b << " " << s.bin_freq[b].size() << " " << std::setprecision(6) << std::fixed << s.bin_freq[b].mean() << " ";
		for (int g = 0 ; g < P1 ; g++) fd << s.bin_val_totals[P1*b+g] << " ";
		fd << s.bin_filtered[b] << " ";
		for (int g = 0 ; g < P1 ; g++) fd << (s.bin_totals[P1*b+g] - s.bin_errors[P1*b+g]) << " ";
		for (int g = 0 ; g < P1 ; g++) fd << s.bin_errors[P1*b+g] << " ";
		for (int g = 0 ; g < P1 ; g++)
		{
			const double rate = s.bin_totals[P1*b+g] > 0 ? s.bin_errors[P1*b+g] * 100.0 / s.bin_totals[P1*b+g] : 0;
			fd << std::setprecision(3) << std::fixed << rate << " ";
		}
		fd << std::setprecision(6) << std::fixed << rounded_r2(corr(s.bin_r2_gt[b])) << " ";
		fd << std::setprecision(6) << std::fixed << rounded_r2(corr(s.bin_r2_ds[b]));
		write_r2_interval(fd, s, b);
		fd << std::endl;
	}
}

// Concordance per calibration bin, for one variant class
void call_set::write_calibration_table(output_file & fd, const class_stats & s, const std::string & title, const std::string & label)
{
	fd << "#Genotype concordance by calibration bin (" << title << ")\n";
	fd << "#" << label << " ";
	if (ploidy > 1) fd << "id start_bin end_bin avg_bin RR_hom_matches RA_het_matches AA_hom_matches RR_hom_mismatches RA_het_mismatches AA_hom_mismatches RR_hom_mismatches_rate_percent RA_het_mismatches_rate_percent AA_hom_mismatches_rate_percent all_mismatches_rate_percent\n";
	else fd << "id start_bin end_bin avg_bin R_matches A_matches R_mismatches A_mismatches R_mismatches_rate_percent A_mismatches_rate_percent all_mismatches_rate_percent\n";

	const int P1 = ploidy + 1;
	const float step_size = 1.0 / N_BIN_CAL;
	for (int b = 0 ; b < N_BIN_CAL ; b++) {
		unsigned long int sumE = 0, sumT = 0;
		for (int g = 0 ; g < P1 ; g++) { sumE += s.cal_errors[P1*b+g]; sumT += s.cal_totals[P1*b+g]; }
		const double errA = sumT? sumE * 100.0 / sumT : 0;

		fd << std::setprecision(2) << std::fixed << label << " " << b << " " << b*step_size << " " << (b+1)*step_size << " " << std::setprecision(3) << std::fixed << b*step_size + step_size/2.0 << " ";
		for (int g = 0 ; g < P1 ; g++) fd << (s.cal_totals[P1*b+g] - s.cal_errors[P1*b+g]) << " ";
		for (int g = 0 ; g < P1 ; g++) fd << s.cal_errors[P1*b+g] << " ";
		for (int g = 0 ; g < P1 ; g++)
		{
			const double rate = s.cal_totals[P1*b+g] > 0 ? s.cal_errors[P1*b+g]*100.0 / s.cal_totals[P1*b+g] : 0;
			// AA rate with 4 decimals
			fd << std::setprecision(g == 2 ? 4 : 6) << std::fixed << rate << " ";
		}
		fd << std::setprecision(6) << std::fixed << errA;
		fd << std::endl;
	}
}
