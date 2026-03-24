#!/bin/bash nextflow

process MrLink2 {
    scratch '$TMPDIR'

    tag "${gene}"

    input:
        tuple path(finemapped_results), path(eqtls), path(ld, stageAs: "ld"), val(i2), path(ref), val(maxN), val(minN), val(normalise_effects), val(reverse_mr), val(gene), path(gtf), path(cis_trans) 

    output:
        path("gene=*")

    shell:
        """
        MRLink2.R \
        --gene_id !{gene} \
        --i2_thresh !{i2} \
        --reference !{ref} \
        --maxN_thresh !{maxN} \
        --minN_thresh !{minN} \
        --finemapped_results !{finemapped_results} \
        --eqtl_folder !{eqtls} \
        --ld_folder ld \
        --normalise_effects !{normalise_effects} \
        --output !{gene}_MRLink2.txt \
        --gtf !{gtf} \
        --reverse_mr !{reverse_mr} \
        --cis_trans_filter !{cis_trans}
        """

}

process GatherResults {
    scratch '$TMPDIR'

    tag "combine results"

    input:
        path mrlink2_dirs

    output:
        path "results"

    publishDir "${params.OutputDir}/", mode: 'move', overwrite: true, pattern: "results"

    script:
    """
    mkdir results

    cp -rL ${mrlink2_dirs} results/.

    rm -r gene=*

    """

}

process CombineResults {
    scratch '$TMPDIR'

    tag "combine results"

    input:
        path outputfolder

    output:
        tuple path("combined_results.*"), path("results")
        

    publishDir "${params.OutputDir}/", mode: 'move', overwrite: true, pattern: "combined_results.*"
    publishDir "${params.OutputDir}/", mode: 'move', overwrite: true, pattern: "results"

    shell:
        """
        mkdir results

        cp -rL gene=* results/

        rm -r gene=*

        combine_outputs.R \
        --folder results
        """

}

workflow MRLINK2 {
    take:
        data

    main:
        mrlink2_output_ch = MrLink2(data)

    emit:
        mrlink2_output_ch
}

workflow GATHERRESULTS {
    take:
        data

    main:
        gatherresults_output_ch = GatherResults(data)

    emit:
        gatherresults_output_ch
}

workflow COMBINERESULTS {
    take:
        data

    main:
        combineresults_output_ch = CombineResults(data)

    emit:
        combineresults_output_ch
}
