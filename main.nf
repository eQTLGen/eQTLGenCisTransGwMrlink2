#!/usr/bin/env nextflow

/*
 * enables modules
 */
nextflow.enable.dsl = 2


def helpmessage() {

log.info"""

CisTransMrlink2 v${workflow.manifest.version}"
===========================================================
Pipeline for running MRLink2 cis-MR analyses (https://www.nature.com/articles/s41467-020-20885-8) between cis- and trans-eQTL loci in eQTLGen eQTL summary statistics.

Usage:

nextflow run main.nf 
--eqtl_files \
--ld_reference \
--allele_info \
--gtf \
--OutputDir

Mandatory arguments:
--eqtl_files                eQTLGen parquet dataset.
--finemapped                eQTLGen file with fine-mapped eQTL results.
--ld_reference              Folder with permuted LD reference files.
--allele_info               Parquet file with alleles and SNP positions for eQTL dataset.
--gtf                       GTF file for gene annotation.

Optional arguments:
--OutputDir                 Output directory. Defaults to "results".
--normalise_effects         Whether to normalise effects. Defaults to true.
--reverse_mr                Whether to run trans-cis reverse MR on the same go. Defaults false
--i2_thresh                 Heterogeneity threshold. Defaults to 100 (<100%).
--maxN_thresh               Per gene maximal sample size threshold to include variants. Defaults to 0.8 (SNPs with >=0.8*max(N)).
--minN_thresh               Minimal sample size threshold. Defaults to 0 (no filtering).
--cis_gene_filter           Optional filter for the cis-eQTL genes. By default, all genes are queried.
--cis_trans_filter          Optional filter for the cis-trans eQTL gene pairs.
--combine_single_file       Optionally combine all results to single txt file. Only use if you run the analysis on relatively small set of cis-trans genes!
""".stripIndent()

}

if (params.help){
    helpmessage()
    exit 0
}

// Default parameters
params.OutputDir = 'results'
params.p_thresh = 5e-8
params.i2_thresh = 100
params.maxN_thresh = 0.8
params.minN_thresh = 0
params.cis_gene_filter = 'data/help_input.txt'
params.cis_trans_filter = 'data/help_input_cis_trans.txt'
params.normalise_effects = true
params.reverse_mr = false
params.combine_single_file = false

//Show parameter values
log.info """=======================================================
eQTLGen cis-trans MR pipeline v${workflow.manifest.version}"
======================================================="""
def summary = [:]
summary['Pipeline Version']                         = workflow.manifest.version
summary['Current user']                             = "$USER"
summary['Current home']                             = "$HOME"
summary['Current path']                             = "$PWD"
summary['Working dir']                              = workflow.workDir
summary['Script dir']                               = workflow.projectDir
summary['Config Profile']                           = workflow.profile
summary['Container Engine']                         = workflow.containerEngine
if(workflow.containerEngine) summary['Container']   = workflow.container
summary['Output directory']                         = params.OutputDir
summary['eQTL results']                             = params.eqtl_files
summary['Permuted LD reference']                    = params.ld_reference
summary['Finemapped results']                       = params.finemapped
summary['Allele info file']                         = params.allele_info
summary['GTF file']                                 = params.gtf
summary['I2 threshold']                             = params.i2_thresh
summary['maxN threshold']                           = params.maxN_thresh
summary['minN threshold']                           = params.minN_thresh
summary['Normalise effects']                        = params.normalise_effects
summary['Reverse MR']                               = params.reverse_mr
summary['cis-trans filter']                         = params.cis_trans_filter
summary['Combine to single file']                   = params.combine_single_file
// import modules
include { MRLINK2; COMBINERESULTS; GATHERRESULTS; MrLink2; CombineResults; GatherResults } from './modules/CisTransMr.nf'

log.info summary.collect { k,v -> "${k.padRight(21)}: $v" }.join("\n")
log.info "======================================================="

// Define argument channels
// Get eQTL channel
finemapped_ch = Channel.fromPath(params.finemapped)
empirical_ch = Channel.fromPath(params.eqtl_files, type: 'dir')
ld_ref_ch = Channel.fromPath(params.ld_reference, type: 'dir')
allele_ch = Channel.fromPath(params.allele_info)
gtf_ch = Channel.fromPath(params.gtf)
cis_trans_ch = Channel.fromPath(params.cis_trans_filter)

// Define parameter channels
i2_thresh = Channel.value(params.i2_thresh)
maxN_thresh = Channel.value(params.maxN_thresh)
minN_thresh = Channel.value(params.minN_thresh)
normalise_effects = Channel.value(params.normalise_effects)
reverse_mr = Channel.value(params.reverse_mr)
combine_single_file = Channel.value(params.combine_single_file)

workflow {

    pairs_file = file(params.cis_trans_filter)
    n_lines = pairs_file.readLines().size()

    if( n_lines > 1 ) {
        log.info "Cis-trans pairs detected"

        gene_ch = Channel
            .fromPath(params.cis_trans_filter)
            .splitCsv(header: true, sep: '\t')
            .map { row -> row.cis }
            .unique()

        mrlink2_input_ch = finemapped_ch
        .combine(empirical_ch)
        .combine(ld_ref_ch)
        .combine(i2_thresh)
        .combine(allele_ch)
        .combine(maxN_thresh)
        .combine(minN_thresh)
        .combine(normalise_effects)
        .combine(reverse_mr)
        .combine(gene_ch)
        .combine(gtf_ch)
        .combine(cis_trans_ch)
       

    } else {

        mrlink2_input_ch = finemapped_ch
        .combine(empirical_ch)
        .combine(ld_ref_ch)
        .combine(i2_thresh)
        .combine(allele_ch)
        .combine(maxN_thresh)
        .combine(minN_thresh)
        .combine(normalise_effects)
        .combine(reverse_mr)
        .combine(gene_ch)
        .combine(gtf_ch)
        .combine(cis_trans_ch)
    }

        mrlink2_out = MRLINK2(mrlink2_input_ch)


        if (params.combine_single_file) {

        COMBINERESULTS(mrlink2_out.collect())

        } else {

        GATHERRESULTS(mrlink2_out.collect())

        }
        
}
workflow.onComplete {
    println ( workflow.success ? "Pipeline finished!" : "Something crashed...debug!" )
}
