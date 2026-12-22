#!/usr/bin/env nextflow
nextflow.enable.dsl = 2

process TranslateToProtein {
    // This process translates the coding CDS of influenza samples into protein sequences.
    // It uses the seqkit translate command to perform the translation, and outputs the resulting protein FASTA files.
    errorStrategy 'ignore'

    input:
    tuple val(sample_id), path(cds_files), path(aligned_cds_files)

    output:
    tuple val(sample_id), path("samples/${sample_id}/proteins/*_PROT.fasta"), emit: results
    tuple val(sample_id), path("${sample_id}_*_PROT_aligned.fasta"), emit: aligned
    tuple val(sample_id), path("TPerrors.log"), optional: true, emit: errors


    script:
    
    """
    mkdir -p "samples/${sample_id}/proteins"
    # Translate the CDS files
    for cds_fasta in *_CDS.fasta; do
        prot_fasta="\$(basename "\${cds_fasta}" _CDS.fasta)_PROT.fasta"
        
        if [[ -f "\${cds_fasta}" ]]; then
            # Use seqkit translate to convert the CDS fasta to protein fasta
            seqkit translate "\${cds_fasta}" > "samples/${sample_id}/proteins/\${prot_fasta}"
        else
            echo "TranslateToProtein: CDS FASTA file \${cds_fasta} not found for sample ${sample_id}, skipping translation for this file." >> "TPerrors.log"
        fi
    done
    # Translate the aligned CDS files
    for aligned_cds in ${aligned_cds_files}; do
        if [[ -f "\${aligned_cds}" ]]; then
            # Strip the sample id first: ids such as EPI_ISL_20451168 contain underscores, so a plain
            # cut -d'_' -f2 would return "ISL" for every protein and overwrite one output 13 times
            protname_tail="\${aligned_cds#${sample_id}_}"
            protname="\${protname_tail%%_*}"
            output_name="${sample_id}_\${protname}_PROT_aligned.fasta"
            
            seqkit translate "\${aligned_cds}" > "\${output_name}"
        else
            echo "TranslateToProtein: Aligned CDS file \${aligned_cds} not found for sample ${sample_id}, skipping." >> "TPerrors.log"
        fi
    done
    """
}
    
