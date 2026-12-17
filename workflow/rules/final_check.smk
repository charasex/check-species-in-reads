# Rules for the final quality verdict of each PoolSeq (GOOD / BAD + reason).
# Needs the variables `tool`, `OUTDIR` and `samples_df` defined in the main snakefile.

def quality_inputs(wildcards):
    """Kraken report and/or BLAST table, depending on config['tools']."""
    base = f"{OUTDIR}/{wildcards.species}/PoolSeq_check/{wildcards.species}_{wildcards.sex}"
    inputs = {}
    if tool in ("kraken", "both"):
        inputs["kraken"] = base + "_kraken.report"
    if tool in ("kmer", "both"):
        inputs["blast"] = base + "_blast_output.tsv"
    return inputs

rule quality_summary:
    """
    One JSON per sample: quality (GOOD/BAD/UNKNOWN), status, % of expected species, % of contamination.
    """
    input:
        unpack(quality_inputs)
    output:
        json = OUTDIR + "/{species}/PoolSeq_check/{species}_{sex}_quality.json"
    conda:
        "../envs/r_plots.yaml"      
    script:
        "../scripts/quality_summary.R"

# OPTIONAL: merge all per-sample JSON files into one JSON + one TSV (one line per sample).
rule aggregate_quality:
    input:
        expand(
            OUTDIR + "/{species}/PoolSeq_check/{species}_{sex}_quality.json",
            zip,
            species=samples_df["species_id"],
            sex=samples_df["sex"],
        )
    output:
        json = OUTDIR + "/PoolSeq_quality_summary.json",
        tsv = OUTDIR + "/PoolSeq_quality_summary.tsv"
    run:
        import json

        samples = []
        for path in input:
            with open(path) as handle:
                samples.append(json.load(handle))

        with open(output.json, "w") as handle:
            json.dump(samples, handle, indent=2)

        def pick(sample, tool_name, key):
            result = sample.get(tool_name)
            value = result.get(key) if result else None
            return "" if value is None else str(value)

        columns = ["sample", "expected_species", "sex", "quality", "status", "tools_agree",
                   "needs_review", "kraken_status", "kraken_target_pct", "kraken_contamination_pct",
                   "blast_status", "blast_target_pct", "blast_contamination_pct", "message"]
        with open(output.tsv, "w") as handle:
            handle.write("\t".join(columns) + "\n")
            for s in samples:
                row = [s["sample"], s["expected_species"], s["sex"], s["quality"], s["status"],
                       str(s["tools_agree"]), str(s["needs_review"]),
                       pick(s, "kraken", "status"), pick(s, "kraken", "target_pct"), pick(s, "kraken", "contamination_pct"),
                       pick(s, "blast", "status"), pick(s, "blast", "target_pct"), pick(s, "blast", "contamination_pct"),
                       s["message"]]
                handle.write("\t".join(row) + "\n")
