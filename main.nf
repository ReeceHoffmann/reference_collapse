include { decompress } from "./modules/decompress.nf"

params.reference = "input/reference.json"

workflow  {

    main:
    def organize_sequences_py = file("scripts/organize_sequences.py")

    otu_paths = organize_sequences(file(params.reference), organize_sequences_py) | flatten

    cluster_paths = otu_paths
        | flatMap { p ->
            p.listFiles().collect { fp -> tuple(p.baseName, fp) }
        }
        | cluster_with_cdhit
        | collect

}

process repair_reference {
    cpus 1
    memory "5 GB"

    input:
    path reference
    path repair_py

    output:
    path "reference.json"

    script:
    """
    python3 ${repair_py} ${reference}
    mv reference_repaired.json reference.json
    """
}

process organize_sequences {
    cpus 1
    memory "200 MB"

    input:
    path reference
    path organize_sequences_py

    output:
    path "output/*"

    script:
    """
    python3 ${organize_sequences_py} ${reference} output
    """
}

process cluster_with_cdhit {
    cache "lenient"
    cpus 3
    memory "12 GB"
    publishDir "results/clusters"

    input:
    tuple val(otu_id), path(segment_path)

    output:
    path "output_*"

    script:
    def output_path = "output_${otu_id}_${segment_path.baseName}"
    """                          
    mkdir -p '${output_path}'    
    cd-hit-est -T 2 -d 0 -c 0.99 -M 10000 -i '${segment_path / "sequences.fa"}' -o '${output_path}/clustered.fa'
    """
}



