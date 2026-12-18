<!-- badges: start -->
[![Version](https://img.shields.io/badge/version-3.2.0-green.svg)](https://shields.io/)
[![License: GPL v3](https://img.shields.io/badge/License-GPLv3-blue.svg)](https://www.gnu.org/licenses/gpl-3.0)
[![Bioconda downloads](https://img.shields.io/conda/dn/bioconda/selscan.svg?label=bioconda%20downloads)](https://anaconda.org/bioconda/selscan)
[![Bioconda version](https://img.shields.io/conda/vn/bioconda/selscan.svg)](https://anaconda.org/bioconda/selscan)
[![install with bioconda](https://img.shields.io/badge/install%20with-bioconda-brightgreen.svg?style=flat)](http://bioconda.github.io/recipes/selscan/README.html)
<!--badges: end -->


# selscan -- a program to calculate EHH-based scans for positive selection in genomes

Copyright (C) 2014  Zachary A Szpiech

selscan currently implements EHH, iHS, XP-EHH, nSL, XP-nSL and iHH12.    

It should be run separately for each chromosome and population (or population    
pair for XP-EHH).  selscan is 'dumb' with respect ancestral/derived coding and   
simply expects haplotype data to be coded 0/1.  Unstandardized iHS/nSL scores are    
thus reported as log(iHH1/iHH0) based on the coding you have provided.   

## 📚 Citations
```
A Rahman, TQ Smith, ZA Szpiech. (2026) Human Population Genetics and Genomics. 2026;6(2):0005. 
	doi: https://doi.org/10.47248/hpgg2606020005
A Rahman, TQ Smith, ZA Szpiech. (2025) Fast and Memory-Efficient Dynamic Programming Approach for Large-Scale EHH-Based Selection Scans. 
	Molecular biology and evolution, 42(11), msaf275.
ZA Szpiech (2024) selscan 2.0: scanning for sweeps in unphased data. Bioinformatics, 40(1), btae006.
	doi: https://doi.org/10.1093/bioinformatics/btae006
ZA Szpiech and RD Hernandez (2014) selscan: an efficient multi-threaded program 
	to calculate EHH-based scans for positive selection. Molecular Biology and Evolution 
	31: 2824-2827.
J-X Han and A Manica (2026) tidygensel and gensel: exact EHH-based selection
	scans with the positional Burrows-Wheeler transform. bioRxiv
	2026.12.15.774234. doi: https://doi.org/10.64898/2026.12.15.774234
R Durbin (2014) Efficient haplotype matching and storage using the
	positional Burrows-Wheeler transform (PBWT). Bioinformatics 30: 1266-1272.
	doi: https://doi.org/10.1093/bioinformatics/btu014
ZA Szpiech et al. (2021) Application of a novel haplotype-based scan for local adaptation 
	to study high-altitude adaptation in rhesus macaques. Evolution Letters 
	doi: https://doi.org/10.1002/evl3.232
R Torres et al. (2018) Human demographic history has amplified the effects of
	background selection across the genome. PLoS Genetics 15: e1007898.
N Garud et al. (2015) Recent selective sweeps in North American Drosophila
	melanogaster show signatures of soft sweeps. PLoS Genetics 11: 1–32.
A Ferrer-Admetlla et al. (2014) On detecting incomplete soft or hard selective sweeps
	using haplotype structure. Molecular Biology and Evolution 31: 1275-1291.
K Wagh et al. (2012) Lactase Persistence and Lipid Pathway Selection in the Maasai. PloS ONE 7: e44751.
PC Sabeti et al. (2007) Genome-wide detection and characterization of positive 
	selection in human populations. Nature 449: 913–918.
BF Voight et al. (2006) A map of recent positive selection in the human 
	genome. PLoS Biology 4: e72.
PC Sabeti et al. (2002) Detecting recent positive selection in the human 
	genome from haplotype structure. Nature 419: 832–837.
```

## 🛠️ Installation from source 

```bash
git clone https://github.com/szpiech/selscan/
cd selscan && git checkout main
cd src && make
make check     # optional: run the regression suite
```

selscan requires a C++17 compiler and zlib. The same Makefile works on Linux, macOS, and Windows (MSYS2). See INSTALL for build options.

## 📦 Precompiled Binaries

Binaries for Linux (x86_64, glibc 2.28 or newer), macOS (universal, macOS 11 or newer), and Windows (x86_64) are attached to each [release](https://github.com/szpiech/selscan/releases). Binaries for earlier versions are in the history of `bin/` and `releases/`.

## 📖 Usage   

For details, refer to the manual.

Missing genotypes are not allowed, and selscan stops with an error at any '.' allele. The options below are the output of `selscan --help` and `selscan norm --help`.

### selscan

```

selscan v3.2.0 -- a program to calculate EHH-based scans for positive selection in genomes.
Source code and binaries can be found at <https://www.github.com/szpiech/selscan>.

selscan currently implements EHH, iHS, XP-EHH, XP-nSL, iHH12 and nSL.

Citations:

selscan: ZA Szpiech and RD Hernandez (2014) MBE 31: 2824-2827.
         ZA Szpiech (2024) Bioinformatics 40: btae006.
         A Rahman, TQ Smith, and ZA Szpiech (2025). MBE, 42(11), msaf275.
         A Rahman, TQ Smith, and ZA Szpiech (2026). HPGG, 6(2), 0005. https://doi.org/10.47248/hpgg2606020005
PBWT algorithm (the default): J-X Han and A Manica (2026) bioRxiv. https://doi.org/10.64898/2026.12.15.774234
                              R Durbin (2014) Bioinformatics 30: 1266-1272.
iHH12: R Torres et al. (2018) PLoS Genetics 15: e1007898.
       N Garud et al. (2015) PLoS Genetics 11: 1–32.
nSL: A Ferrer-Admetlla et al. (2014) MBE 31: 1275-1291.
XP-nSL: Szpiech et al. (2021) Evol Lett 5: 408-421.
XP-EHH: PC Sabeti et al. (2007) Nature 449: 913–918.
        K Wagh et al. (2012) PloS ONE 7: e44751.
iHS: BF Voight et al. (2006) PLoS Biology 4: e72.
EHH: PC Sabeti et al. (2002) Nature 419: 832–837.

To calculate EHH:

./selscan --ehh <locusID> --vcf <vcf> --map <mapfile> --out <outfile>

To calculate iHS:

./selscan --ihs --vcf <vcf> --map <mapfile> --out <outfile>

To calculate nSL:

./selscan --nsl --vcf <vcf> --out <outfile>

To calculate XP-nSL:

./selscan --xpnsl --vcf <vcf> --vcf-ref <vcf> --out <outfile>

To calculate iHH12:

./selscan --ihh12 --vcf <vcf> --map <mapfile> --out <outfile>

To calculate XP-EHH:

./selscan --xpehh --vcf <vcf> --vcf-ref <vcf> --map <mapfile> --out <outfile>

----------Command Line Arguments----------

--algorithm <string>: Algorithm for iHS, nSL, XP-EHH, XP-nSL and iHH12: pbwt (positional
	Burrows-Wheeler transform; Han and Manica 2026) or classic (extend
	haplotypes from each core). Both give the same scores. EHH, EHH12 and pi
	always use classic.
	Default: pbwt

--alt <bool>: Set this flag to calculate homozygosity based on the sum of the
	squared haplotype frequencies in the observed data instead of using
	binomial coefficients.
	Default: false

--cutoff <double>: The EHH decay cutoff. nSL integrates without a cutoff
	(see --max-extend-nsl).
	Default: 0.05

--ehh <string>: Calculate EHH at the given loci (comma-separated locus IDs:
	locus1,locus2,...), one output file per locus. Columns: chr, pdist, gdist
	(physical and genetic distance from the locus), derEHH and ancEHH (EHH of
	the haplotypes carrying the '1' and the '0' allele at the locus), EHH (all haplotypes).
	Default: __NO_LOCUS__

--ehh-win <int>: When calculating EHH, this is the length of the window in bp
	in each direction from the query locus.
	Default: 100000

--ehh12 <string>: Calculate EHH12 at the given loci (comma-separated locus IDs),
	one output file per locus. Columns: chr, pdist, gdist, ehh1 (EHH of all
	haplotypes), ehh12 (EHH12) and ehh2d1 (EHH2/1).
	Default: __NO_LOCUS__

--filter-vcf <bool>: Filter VCF to keep only biallelic SNPs with canonical alleles (A, C, G, T); excludes indels/MNPs/ambiguous bases.
	Default: false

--gap-scale <int>: Gap scale parameter in bp. If a gap is encountered between
	two snps > GAP_SCALE and < MAX_GAP, then the genetic distance is
	scaled by GAP_SCALE/GAP.
	Default: 20000

--hap <string>: A hapfile with one row per haplotype, and one column per
	variant. Variants should be coded 0/1
	Default: __hapfile1

--help <bool>: Prints this help dialog.
	Default: false

--ihh12 <bool>: Set this flag to calculate iHH12.
	Default: false

--ihs <bool>: Set this flag to calculate iHS.
	Default: false

--ihs-detail <bool>: Set this flag to write out left and right iHH scores for '1' and '0' in addition to iHS.
	Default: false

--keep-low-freq <bool>: Include low frequency variants in the construction of your haplotypes.
	Default: false

--maf <double>: If a site has a MAF below this value, the program will not use
	it as a core snp.
	Default: 0.05

--map <string>: A mapfile with one row per variant site.
	Formatted <chr> <locusID> <genetic pos> <physical pos>.
	Default: __mapfile

--max-extend <int>: The maximum distance an EHH decay curve is allowed to extend from the core.
	Set <= 0 for no restriction.
	Default: 1000000

--max-extend-nsl <int>: The maximum distance an nSL haplotype is allowed to extend from the core.
	Set <= 0 for no restriction.
	Default: 100

--max-gap <int>: Maximum allowed gap in bp between two snps.
	Default: 200000

--multi-param <string>: Specify a JSON file with multiple parameter sets.
	Each set should match the structure of command-line arguments.
	The program will run the analysis for each set, generating separate outputs.
	Useful for batch processing and exploring different configurations.

	Default: __jsonFile

--nsl <bool>: Set this flag to calculate nSL.
	Default: false

--out <string>: The basename for all output files.
	Default: outfile

--pi <bool>: Set this flag to calculate mean pairwise sequence difference in non-overlapping windows.
	Default: false

--pi-win <int>: Window size in bp for calculating pi.
	Default: 100

--pmap <bool>: Use physical map instead of a genetic map.
	Default: false

--ref <string>: A hapfile with one row per haplotype, and one column per
	variant. Variants should be coded 0/1. This is the 'reference'
	population for XP calculations.  Ignored otherwise.
	Default: __hapfile2

--skip-low-freq <bool>: **This flag is now on by default. If you want to include low frequency variants
in the construction of your haplotypes please use the --keep-low-freq flag.
	Default: false

--thap <string>: A hapfile in IMPUTE hap format with one column per haplotype, and one row per
	variant. Variants should be coded 0/1
	Default: __thapfile1

--thap-ref <string>: A hapfile in IMPUTE hap format with one column per haplotype, and row per
	variant. Variants should be coded 0/1. This is the 'reference'
	population for XP calculations.  Ignored otherwise.
	Default: __thapfile2

--threads <int>: The number of threads to spawn during the calculation.
	Partitions loci across threads. VCF files are also parsed in parallel.
	Default: 1

--tped <string>: A TPED file containing haplotype and map data.
	Variants should be coded 0/1
	Default: __hapfile1

--tped-ref <string>: A TPED file containing haplotype and map data.
	Variants should be coded 0/1. This is the 'reference'
	population for XP calculations and should contain the same number
	of loci as the query population. Ignored otherwise.
	Default: __hapfile2

--trunc-ok <bool>: If an EHH decay reaches the end of a sequence before reaching the cutoff,
	integrate the curve anyway.
	Normal function is to disregard the score for that core.
	Default: false

--unphased <bool>: Set this flag to use multilocus genotypes.
	Default: false

--vcf <string>: A VCF file containing haplotype data. Give a genetic map
	with --map, or use --pmap for physical distance (nSL and XP-nSL
	need neither).
	Default: __hapfile1

--vcf-ref <string>: A VCF file containing haplotype data for the 'reference'
	population in XP calculations. Variants should be coded 0/1.
	Sites are paired with --vcf by position and REF/ALT; unpaired
	sites are dropped and counted in the log. Ignored otherwise.
	Default: __hapfile2

--wagh <bool>: Set this flag to calculate XP-EHH using definition of EHH which
	separates core SNP alleles in the denominator.
	Default: false

--xpehh <bool>: Set this flag to calculate XP-EHH.
	Default: false

--xpnsl <bool>: Set this flag to calculate XP-nSL.
	Default: false
```

### selscan norm

```
 -- norm: a program for downstream analysis of selscan output
    Source code and binaries can be found at
    	<https://www.github.com/szpiech/selscan>
    
    Citations:
    
    selscan: ZA Szpiech and RD Hernandez (2014) MBE 31: 2824-2827.
            ZA Szpiech (2024) Bioinformatics 40: btae006.
            A Rahman, TQ Smith, and ZA Szpiech (2025). MBE, 42(11), msaf275.
            A Rahman, TQ Smith, and ZA Szpiech (2026). HPGG, 6(2), 0005. https://doi.org/10.47248/hpgg2606020005.
    PBWT algorithm (the default): J-X Han and A Manica (2026) bioRxiv. https://doi.org/10.64898/2026.12.15.774234
                                  R Durbin (2014) Bioinformatics 30: 1266-1272.
    iHH12: R Torres et al. (2018) PLoS Genetics 15: e1007898.
        N Garud et al. (2015) PLoS Genetics 11: 1–32.
    nSL: A Ferrer-Admetlla et al. (2014) MBE 31: 1275-1291.
    XP-nSL: Szpiech et al. (2021) Evol Lett 5: 408-421.
    XP-EHH: PC Sabeti et al. (2007) Nature 449: 913–918.
            K Wagh et al. (2012) PloS ONE 7: e44751.
    iHS: BF Voight et al. (2006) PLoS Biology 4: e72.
    EHH: PC Sabeti et al. (2002) Nature 419: 832–837.
    
    To normalize selscan output across frequency bins:
    
    selscan norm [--ihs|--xpehh|--nsl|--xpnsl|--ihh12] --files <file1.*.out> ... <fileN.*.out>
    
    To normalize selscan output and analyze non-overlapping windows of fixed bp for 
    extreme scores:
    
    selscan norm [--ihs|--xpehh|--nsl|--xpnsl|--ihh12] --files <file1.*.out> ... <fileN.*.out> --bp-win

----------Command Line Arguments----------

--bins <int>: The number of frequency bins in [0,1] for score normalization.
	Default: 100

--bp-win <bool>: Use fixed-size bp windows (variable SNP count); outputs .windows with max/min score.
    	Each file must hold one chromosome, sorted by position.

	Default: false

--crit-percent <double>: Set the critical value such that a SNP with iHS in the most extreme CRIT_PERCENT tails (two-tailed) is marked as an extreme SNP.
    	Not used by default.
	Default: -1.00

--crit-val <double>: Set the critical value such that a SNP with |iHS| >= CRIT_VAL is marked as an extreme SNP.  Default as in Voight et al.
	Default: 2.00

--files <string1> ... <stringN>: A list of selscan output files, delimited by whitespace,
    	for joint normalization. Each file starts with the header selscan writes:
    	iHS:    chr id pos freq ihh1 ihh0 ihs (four more columns with --ihs-detail)
    	nSL:    chr id pos freq ihh1 ihh0 nsl
    	XP-EHH: chr id pos gpos p1 ihh1 p2 ihh2 xpehh
    	XP-nSL: chr id pos gpos p1 sL1 p2 sL2 xpnsl
    	iHH12:  chr id pos freq ihh12
    	Output from selscan before v3 has no header and no chr column, and is
    	not accepted.
	Default: __infile__

--fine-percentile <bool>: If set, will use fine grain percentiles (1,2,3,...,100) for normalization.
	Default: false

--first <bool>: Output only the first file's normalization.
	Default: false

--gene-background <string>: Provide a .genetable for background gene set for permutation test.
	Default: __genebackground__

--gene-bed <string>: Provide a .bed file (<chr> <start> <end> <gene>) with gene annotations. 
	Default: __filebed__

--gene-gtf <string>: Provide a .gtf file with gene annotations. Extracts protein-coding genes only. Supports gzipped files
	Default: __filegtf__

--gene-out <string>: File name for the gene table. By default it is written next to the first
	normalized input, as <input>.<BED or GTF file name>.genetable.
	Default: __geneout__

--gene-target <string>: Provide a .genetable for target gene set for permutation tests.
	Default: __genetarget__

--help <bool>: Prints this help dialog.
	Default: false

--ihh12 <bool>: Do ihh12 normalization.
	Default: false

--ihs <bool>: Do iHS normalization.
	Default: false

--log <string>: The log file name.
	Default: norm.log

--log-input <string>: A norm log from an earlier run. The means and variances in it
    	(per frequency bin for iHS and nSL) are used to normalize --files.
    	For iHS and nSL the number of bins is read from the log, and --bins,
    	if given, must agree. Cannot be used with --qbins.
	Default: __logfile__

--log-only <bool>: If set, outputs only the log file with normalization info (mean, variance) and skips normalized output. Useful with --log-input.
	Default: false

--min-snps <int>: Only consider a bp window if it has at least this many SNPs.
	Default: 10

--norm-files <string1> ... <stringN>: Provide a list of normalized selscan output files to be used for window-based output and/or gene annotation (requires --gene-bed and/or --bp-win).
	Default: __filenorm__

--nsl <bool>: Do nSL normalization.
	Default: false

--perm-seed <int>: Random seed for the gene-set permutation test (default: seeded from the clock; the seed used is printed).
	Default: -1

--qbins <int>: Outlying windows are binned by number of sites within each
    	window.  This is the number of quantile bins to use.
	Default: 10

--win-files <string1> ... <stringN>: Provide a .windows file generated by selscan norm to be annotated with gene names (requires --gene-bed).
	Default: __filewin__

--winsize <int>: The non-overlapping window size for calculating the percentage
    	of extreme SNPs.
	Default: 100000

--xpehh <bool>: Do XP-EHH normalization.
	Default: false

--xpnsl <bool>: Do XP-nSL normalization.
	Default: false
```

## 📝 Change Log
```
Unreleased - selscan v3.2.0: Much faster scans with the positional Burrows-Wheeler transform.
    - NEW: --algorithm pbwt, now the default, computes iHS, nSL, XP-EHH, XP-nSL and iHH12 with the positional Burrows-Wheeler transform (Han and Manica 2026, https://doi.org/10.64898/2026.12.15.774234). Scores are the same as with --algorithm classic, the method of earlier versions, except that the last printed digit can differ. On 10,000 individuals x 1,000,000 sites, whole runs were 13-49 times faster with one thread and 11-42 times faster with eight; on 2,000 haplotypes x 20,000 loci, 7-14 times faster with one thread and 2-5 times faster with eight.
    - NEW: --threads also speeds up reading VCF files, which was the slowest step of large PBWT runs.
    - NEW: A VCF file with a second #CHROM header that has a different number of samples is an error.
    - Fixed: iHH12 at monomorphic loci, which only --maf 0 keeps, counted one haplotype group too many. Scores there were wrong, and small samples could crash.
    - Fixed: --ehh12 at a monomorphic locus could write past the end of an array.
    - Fixed: --unphased with one or two individuals wrote past the end of an array.

12NOV2026 - selscan v3.1.0: Bug fixes, corrected definitions, and faster loading and scans.
    - WARNING: nSL, iHH12, XP-nSL, and --alt values differ from v3.0.x because they now follow their definitions (see Changed).
    - Changed: nSL has no EHH cutoff and is limited only by --max-extend-nsl.
    - Changed: iHH12 stops when EHH12 falls below --cutoff and applies the gap scale once (it was applied twice).
    - Changed: XP-nSL counts distance in retained sites, as nSL does.
    - Changed: --alt uses squared haplotype frequencies for all statistics.
    - Changed: norm frequency bins are left-closed.
    - Changed: norm writes the gene table next to its first input, as <input>.<BED file name>.genetable. NEW: --gene-out sets its path.
    - Changed: The unphased --ehh table reports EHH for each homozygote class and its complement (ehh2, ehh0, cehh2, cehh0, ehh).
    - Changed: Under --alt, unphased XP-EHH and XP-nSL stop integrating a population once its individuals are all unique, as phased XP and iHS do.
    - Changed: --threads defaults to 1 (it was the number of logical CPUs).
    - Changed: The --pi output has a header line (chr start end pi), a chr column, and tab-separated columns.
    - Changed: On Windows, the characters \ / : * ? " < > | in a --ehh or --ehh12 locus ID become _ in the output file name (the log gives the name).
    - Fixed: Windows builds since v2.1 gave wrong results or crashed for data with more than 32 haplotypes.
    - Fixed: --max-gap is now applied to phased iHS and nSL.
    - Fixed: XP-EHH and XP-nSL no longer drop sites at joint frequency 0.5 or, unphased, sites without heterozygotes.
    - Fixed: Unphased XP population 2 values, the --wagh normalization, and the unphased iHS cutoff.
    - Fixed: A combined run (e.g. --ihs --nsl) now gives the same values as each statistic run alone.
    - Fixed: XP VCF files are paired by position and REF/ALT instead of by line, and unpaired sites are counted in the log.
    - Fixed: The XP readers reject missing ('.') genotypes, which were read as 0.
    - Fixed: Every input format drops all records at a duplicated position.
    - Fixed (norm): Gene tables, window percentiles, --crit-percent (iHH12 is now one-tailed), --log-input, the permutation test, and several crashes.
    - Fixed: --ehh, --ehh12, and --pi crashes. Errors now exit with status 1 and a message.
    - Fixed: iHS and iHH12 no longer drop cores whose EHH decays at the last site before the chromosome edge.
    - Fixed: With --keep-low-freq, monomorphic sites no longer inflate iHS and nSL.
    - Fixed: --hap files with an odd number of haplotypes are read correctly (the last haplotype was ignored).
    - Fixed: Haploid or malformed VCF genotypes are an error. With --unphased they were misread.
    - Fixed: With --vcf and --map, each map position must match its VCF record.
    - Fixed: Blank lines are skipped in hap, thap, tped and map files, and unphased alleles are checked for 0/1 coding.
    - Fixed (norm): --bp-win honours --win-offset and stops if a file holds more than one chromosome or is unsorted. --min-snps must be at least 1.
    - Fixed (norm): --ihs-detail output can be normalized. Input headers are checked before any output is written, and inputs with no data are an error.
    - Fixed: Positions of 2^31 bp or more, or non-numeric positions, are an error (they were silently wrapped).
    - Improved: Clearer messages when a map does not match the genotype file, and the log gives the reason each VCF record was removed.
    - NEW: --version and --perm-seed. --help prints to stdout.
    - Improved: VCF loading is 13-24x faster, iHS 3-5x, and nSL about 7x.
    - selscan no longer requires GSL, and `make check` runs the regression tests.
    - Binaries are attached to GitHub releases instead of being kept in the repository.

30APR2026 - selscan v3.0.1: Fixed issue #162: corrected an issue where BED files were incorrectly interpreted as GTF in norm.cpp and resolved segmentation fault (appearing in linux only) from out-of-bounds access in GeneAnalyzer::annotateWindows.

31MAR2026 - selscan v3.0.0: Normalization and downstream analysis enhanced. 
    - NEW: Normalization integrated: The normalization functionality is now included directly in selscan as the subcommand "selscan norm".
    - NEW: New features added for gene-based analyses: BED/GTF files can be provided for annotating windows and per gene scores.
    - Fixed: --trunc-ok message corrected for XP unphased
    - Added a chromosome column to all selscan outputs; all output files now include a header line describing the columns. (WARNING: this breaks compatibility with previous selscan versions, which did not include headers for iHS/nSL or chr column. Scripts or pipelines expecting no header/chr column will need to be updated.)
    
31MAR2026 - selscan v2.1.3 - Performance and Output Fixes
    - Fixed issue #152: NaN values are now properly removed from output of XPEHH/XPnSL. 
        (Note: this was intended in the previous release but was not applied correctly.)
    - Corrected an unintended memory increase from the previous release (v2.1.2); program now runs faster on low-memory systems.
    - For XPEHH/XPnSL, sites not segregating in the combined population are filtered for faster data loading and improved performance.

10MAR2026 - selscan v2.1.2 - Bug fixes for the scalable version v2.1+: 
	- Removed NaNs from output (fixed issue #152).
	- Fixed a bug affecting input where number of haplotypes is a multiple of 64 causing crashes (fixed issue #154).
	- Updated binaries for compatibility with older macOS versions.
	- Fixed filename for EHH12 output and log.
	- Skips VCF entries with multiple records at the same genomic position.
	- MAF filtering now correctly affects iHH12 (was previously ignored).

26SEP2025 - selscan v2.1.1 - Bug fixes for the fast and memory-efficient version introduced in v2.1:

    - Refined cutoff handling for edge cases, improving correlation with v2.0 outputs.
    - Corrected reporting of sites with low minor allele counts (avoids zero-area and infinite nSL/iHS).
    - Fixed nSL distance cutoff in multi-parameter mode.
    - XP-EHH now uses genetic distance from map files instead of defaulting to physical distance.
    - Binaries updated for compatibility with older GLIBC.
    - Improvements in manual: added a section describing norm usage.
	
09APR2025 - selscan v2.1.0 - Introducing fast and memory-efficient versions for all statistics. See Rahman, et al. (2025) Biorxiv for details. 

	There is a new batch option for efficient processing of multiple statistics or parameters at once. See the manual for full details.
      --multi-param <string>: Specify a JSON file with multiple parameter sets. Each set should match the structure of command-line arguments. The program will run the analysis for each set, generating separate outputs. Useful for batch processing and exploring different configurations.

	Support for impute-style hap format is added (see --thap and --thap-ref).

	norm v1.3.1 - Fixed bug in --bp-win analysis for iHS/nSL where max absolute value was reported as integer. Now reports as double.

17NOV2023 - selscan v2.0.1 - Bug fixes for --ehh flag. Total EHH at the core snp will now be reported correctly (i.e. homozygosity of the site and not as 0). Also implemented --unphased for --ehh, and EHH output files now have a header line.

	   - selscan v2.0.2 - Small change that should result in faster runtime when --pmap set.

22OCT2021 - selscan v2.0.0 - Introducing unphased versions of iHS, nSL, XP-EHH, and XP-nSL. Use with --unphased flag. See ZA Szpiech (2024) Bioinformatics for details. Normalize as you would with the phased 
	statistics.
	
20MAY2020 - selscan v1.3.0 - Log ratios are now output as log10 not natural logs (beware comparisons with raw selscan computations from versions prior to v1.3.0). New statistics implemented.

	--pmap <bool>: Set this flag to use physical distance instead of genetic map

Introduction of XP-nSL, this statistic is a cross population statistic for identifying hard/soft sweeps. Does not require a genetic map. XP-nSL:nSL::XP-EHH:iHS

	--xpnsl <bool>: Set this flag to calculate XP-nSL.
	Default: false

Normalize XP-nSL with --xpnsl flag in norm.

lasugden adds the option to calculate XP-EHH with either definition of EHH. By default, uses original denominator (N choose 2). To use denominator defined in Wagh et al. for better performance on incomplete sweeps, use flag --wagh

	--wagh <bool>: Set this flag to calculate EHH with Wagh denominator. For xpehh only. DO NOT use with --alt
	Default: false

Normalize these computations with --xpehh flag in norm.

norm v1.3.0 - Now supports --xpnsl flag, which is identical to using --xpehh.
--qbins now has a default value of 10 instead of 20.
--bp-win analyses have been changed when analyzing XP-EHH and XP-nSL scores. Since positive scores suggest adaptation in the first (non-ref) population and negative scores suggest adaptation in the second (ref) population, we split windows into those enriched for extreme positive scores and those enriched for extreme negative scores.
min and max scores are given for each window for XP statistics, and the max |score| is reported for iHS and nSL stats.

*.windows output files therefore have additional columns:

For XP stats:
<win start> <win end> <# scores in win> <frac scores gt threshold> <frac scores lt threshold> <approx percentile for gt threshold wins> <approx percentile for lt threshold wins> <max score> <min score>

For iHS and nSL:
<win start> <win end> <# scores in win> <frac scores gt threshold> <frac scores lt threshold> <approx percentile for gt threshold wins> <approx percentile for lt threshold wins> <max score> <min score>


18SEPT2017 - norm v1.2.1a, selcan v1.2.0a iHH12 output files have a header line, XPEHH header line has an extra column name, fixed norm bugs relating to normalization of ihh12 files.

25AUG2017 - norm v1.2.1 released to fix a crash when --nsl flag is used.

18JUL2017 - Support for iHH12 calculations. norm has --ihh12 and --nsl flags.

09JAN2017 - Fixed buggy --crit-percent flag in norm binary.

05SEPT2016 - Fixed misleading error messages when --trunc-ok used.

12FEB2016 - v 1.1.0b - The flag --skip-low-freq is now on by default and no longer has any function.  selscan now filters low frequency variants by default.  A new flag --keep-low-freq is available if you would like to include low frequency variants when building haplotypes (low frequency variants will still be skipped over as core loci), using this option may reduce the power of iHS scans.

28OCT2015 - Updates to norm so that it can handle output from selscan when --ihs-detail is used.

18JUNE2015 - v1.1.0a - When calculating nSL, a mapfile is no longer required for VCF.  Physical distances will be read directly from VCF.  A mapfile specifying physical distances is stille required for .hap files when calculating nSL.  selscan now appropriately reports an error if this is not provided.

15JUNE2015 - Release of 1.1.0. tomkinsc adds the --ihs-detail parameter which, when provided as an adjunct to --ihs, will cause selscan to write out four additional columns to the output file of iHS calculations (in order): derived_ihh_left, derived_ihh_right, ancestral_ihh_left, and ancestral_ihh_right.

An example file row follows, with header added for clarity.

locus           phys-pos        1_freq          ihh_1           ihh_0           ihs             derived_ihh_left     derived_ihh_right    ancestral_ihh_left      ancestral_ihh_right

16133705        16133705        0.873626        0.0961264       0.105545        -0.0934761      0.0505176             0.0456087           0.0539295               0.0516158

From these values we can calculate iHS, but it is preserved in the output for convenience. Having left and right integral information may assist certain machine learning models that gain information from iHH asymmetry. 

selscan can now calculate the nSL statistic described in A Ferrer-Admetlla, et al. (2014) MBE, 31: 1275-1291.  Also introduced a check on map distance ordering.  Three new command line options.

--nsl <bool>: Set this flag to calculate nSL.
	Default: false

--max-extend-nsl <int>: The maximum distance an nSL haplotype is allowed to extend from the core.
	Set <= 0 for no restriction.
	Default: 100

--ihs-detail <bool> : Set this flag to write out left and right iHH scores for '1' and '0' in addition to iHS.

06MAY2015 - Release of 1.0.5. Added basic VCF support.  selscan can now read .vcf and .vcf.gz files but without tabix support.  A mapfile is required when using VCF.  Two new command line options.

13MAY2015 - norm v1.0.5 is released.  norm will now normalize ihs or xpehh scores.  Two new command line options.

--ihs <bool>: Do iHS normalization.

--xpehh <bool>: Do XP-EHH normalization.

Exactly one of these must be specified when running norm (e.g. selscan norm --ihs --files *.ihs.out or selscan norm --xpehh --files *.xpehh.out).

--vcf <string>: A VCF file containing haplotype data.
	A map file must be specified with --map.

--vcf-ref <string>: A VCF file containing haplotype and map data.
	Variants should be coded 0/1. This is the 'reference'
	population for XP-EHH calculations and should contain the same number
	of loci as the query population. Ignored otherwise.

07JAN2015 - norm bug fix and --skip-low-freq works for single EHH queries.

12NOV2014 - The program norm has been updated to allow for user defined critical values.  Two new command line options.

--crit-percent <double>: Set the critical value such that a SNP with iHS in the most extreme CRIT_PERCENT tails (two-tailed) is marked as an extreme SNP.
	Not used by default.

--crit-val <double>: Set the critical value such that a SNP with |iHS| > CRIT_VAL is marked as an extreme SNP.  Default as in Voight et al.
	Default: 2.00

17OCT2014 - Release of 1.0.4. A pairwise sequence difference module has been introduced.  This module isn't multithreaded at the moment, but still runs quite fast.  Calculating pi in 100bp windows with 198 haplotypes with 707,980 variants on human chr22 finishes in 77s on the test machine.  Using 100kb windows, it finishes in 34s.  Two new command line options.

--pi <bool>: Set this flag to calculate mean pairwise sequence difference in non-overlapping windows.
	Default: false

--pi-win <int>: Window size in bp for calculating pi.
	Default: 100

15SEP2014 - Release of 1.0.3.  **A critical bug in the XP-EHH module was introduced in version 1.0.2 and had been fixed in 1.0.3.  Do not use 1.0.2 for calculating XP-EHH scores.**  Thanks to David McWilliams for finding this error.  1.0.3 also introduces support for gzipped input files.  You may pass hap.gz, map.gz. and tped.gz files interchangably with unzipped files using the same command line arguments.  A new command line option is available.

--trunc-ok <bool>: If an EHH decay reaches the end of a sequence before reaching the cutoff,
	integrate the curve anyway (iHS and XPEHH only).
	Normal function is to disregard the score for that core.
	Default: false

17JUN2014 - Release of 1.0.2.  General speed improvements have been made, especially with threading.  New support for TPED formatted data and new command line options are available.

--skip-low-freq <bool>: Do not include low frequency variants in the construction of haplotypes (iHS only).
	Default: false

--max-extend: The maximum distance an EHH decay curve is allowed to extend from the core.
	Set <= 0 for no restriction.
	Default: 1000000

--tped <string>: A TPED file containing haplotype and map data.
	Variants should be coded 0/1
	Default: __hapfile1

--tped-ref <string>: A TPED file containing haplotype and map data.
	Variants should be coded 0/1. This is the 'reference'
	population for XP-EHH calculations and should contain the same number
	of loci as the query population. Ignored otherwise.
	Default: __hapfile2

10APR2014 - Release of 1.0.1.  Minor bug fixes. XP-EHH output header is now separated by tabs instead of spaces.  Removed references to missing data (which is not accepted), and introduced error checking in the event of non-0/1 data being provided.

26MAR2014 - Initial release of selscan 1.0.0.
```
