import os

configfile: "5_metagenomics3.yaml"

# Config variables
WORKDIR = config["workdir"]
BINDIR = config["bins"]

# List bins to process
MAGS, = glob_wildcards(f"{BINDIR}/{{mag}}.fa")

rule all:
    input:
        f"{WORKDIR}/metagenomics/gtdbtk/classify/gtdbtk.bac120.summary.tsv",
        f"{WORKDIR}/metagenomics/kegg_merged.tsv"

rule gtdbtk:
    output:
        f"{WORKDIR}/metagenomics/gtdbtk/classify/gtdbtk.bac120.summary.tsv"
    params:
        bindir=BINDIR,
        outdir=f"{WORKDIR}/metagenomics/gtdbtk",
    threads: 4
    resources:
        mem_mb=lambda wildcards, attempt: 128*1024 * 2 ** (attempt - 1),
        runtime=lambda wildcards, attempt: 120 * 2 ** (attempt - 1)
    conda:
        "environments/gtdbtk.yaml"
    shell:
        """
        export GTDBTK_DATA_PATH=/datasets/globe_databases/gtdbtk_db/20241001
        gtdbtk classify_wf \
            --genome_dir {params.bindir} \
            --out_dir {params.outdir} \
            --cpus {threads} \
            --extension fa \
            --skip_ani_screen
        """

rule prodigal:
    input:
        f"{BINDIR}/{{mag}}.fa"
    output:
        gff=f"{WORKDIR}/metagenomics/prodigal/{{mag}}.gff",
        nt=f"{WORKDIR}/metagenomics/prodigal/{{mag}}.fna",
        aa=f"{WORKDIR}/metagenomics/prodigal/{{mag}}.faa"
    threads: 1
    resources:
        mem_mb=lambda wildcards, input, attempt: max(8*1024, int(input.size_mb * 1024) * 2 ** (attempt - 1)),
        runtime=lambda wildcards, input, attempt: max(10, int(input.size_mb * 10) * 2 ** (attempt - 1))
    shell:
        """ 
        mkdir -p $(dirname {output.gff})
        module load pprodigal/1.0.1
        prodigal -i {input} -o {output.gff} -d {output.nt} -a {output.aa} -p single
        """

rule kofam_db:
    output:
        hmm=f"{WORKDIR}/profiles/kofams.hmm",
        index=f"{WORKDIR}/profiles/kofams.hmm.h3m"
    params:
        profiledir=f"{WORKDIR}/profiles"
    threads: 1
    resources:
        mem_mb=8 * 1024,
        runtime=60
    shell:
        """
        module load hmmer/3.3.2
        find {params.profiledir} -type f -name 'K*.hmm' | sort | xargs cat > {output.hmm}
        hmmpress -f {output.hmm}
        """

rule kegg:
    input:
        faa=f"{WORKDIR}/metagenomics/prodigal/{{mag}}.faa",
        db=f"{WORKDIR}/profiles/kofams.hmm.h3m"
    output:
        txt=f"{WORKDIR}/metagenomics/kegg/{{mag}}.txt",
        tsv=f"{WORKDIR}/metagenomics/kegg/{{mag}}.tsv"
    params:
        db=f"{WORKDIR}/profiles/kofams.hmm"
    resources:
        mem_mb=lambda wildcards, input, attempt: max(8*1024, int(os.path.getsize(input.faa) / 1024**2 * 1024 * 4) * 2 ** (attempt - 1)),
        runtime=lambda wildcards, input, attempt: max(20, int(os.path.getsize(input.faa) / 1024**2 * 100) * 2 ** (attempt - 1))
    threads: 1
    shell:
        """
        module load hmmer/3.3.2
        hmmscan -o {output.txt} --tblout {output.tsv} -E 1e-10 --noali {params.db} {input.faa}
        """

rule merge_kegg:
    input:
        expand(f"{WORKDIR}/metagenomics/kegg/{{mag}}.tsv", mag=MAGS)
    output:
        f"{WORKDIR}/metagenomics/kegg_merged.tsv"
    run:
        from pathlib import Path
        out_path = Path(output[0])
        out_path.parent.mkdir(parents=True, exist_ok=True)

        records = []
        for tsv in input:
            mag = Path(tsv).stem
            with open(tsv, "r") as fh:
                for line in fh:
                    if not line or line.startswith("#"):
                        continue
                    fields = line.split()
                    if len(fields) >= 5:
                        ko = fields[0]
                        gene = fields[2]
                        evalue = fields[4]
                        records.append((mag, gene, ko, evalue))

        with open(out_path, "w") as out_fh:
            out_fh.write("mag\tgene\tKO\te_value\n")
            for mag, gene, ko, evalue in records:
                out_fh.write(f"{mag}\t{gene}\t{ko}\t{evalue}\n")
