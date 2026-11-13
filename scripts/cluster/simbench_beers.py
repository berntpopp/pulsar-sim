#!/usr/bin/env python3
"""H13: BEERS2 input without a CAMPAREE run: a CAMPAREE-style sample directory built from GENCODE and the
shared Salmon abundance, plus a BEERS2 config derived from the BEERS2 'baby' example config.

    simbench_beers.py <gtf> <quant.sf> <genome.fa> <baby.config.yaml> <out_dir> <packets> <mols/packet> <seed>

Sample directory (CAMPAREE formats, 1-based inclusive exon coordinates as in the BEERS2 example):
  custom_genome_{1,2}.fa  -> the reference (no variants: same footing as the other simulators)
  custom_genome_indels_{1,2}.txt (empty), updated_annotation_{1,2}.txt (GENCODE transcripts)
  gene_quantifications.txt (gene molecule weight = sum of transcript TPM), isoform_psi_value_quantifications
  (TPM share), allelic_imbalance_quantifications (0.5/0.5), intron_quantifications (all 0: no pre-mRNA
  input, because CAMPAREE was not run).
Library: 2x75, unstranded is not modelled by BEERS2's default pipeline (first-strand read layout kept).
"""
import os
import re
import sys
from collections import defaultdict

import yaml


def main():
    gtf, quant, fa, baby, out, packets, mols, seed = sys.argv[1:9]
    tpm = {}
    with open(quant) as fh:
        next(fh)
        for line in fh:
            f = line.split("\t")
            if float(f[3]) > 0:
                tpm[f[0]] = float(f[3])
    ex, meta = defaultdict(list), {}
    for line in open(gtf):
        f = line.rstrip("\n").split("\t")
        if len(f) < 9 or f[2] != "exon":
            continue
        t = re.search(r'transcript_id "([^"]+)"', f[8]).group(1)
        ex[t].append((int(f[3]), int(f[4])))
        if t not in meta:
            g = re.search(r'gene_id "([^"]+)"', f[8]).group(1)
            name = re.search(r'gene_name "([^"]+)"', f[8])
            bt = re.search(r'transcript_type "([^"]+)"', f[8])
            meta[t] = (f[0], f[6], g, name.group(1) if name else g, bt.group(1) if bt else "NA")
    sd = os.path.join(out, "input", "sample1")
    os.makedirs(sd, exist_ok=True)
    os.makedirs(os.path.join(out, "molecules", "sample1"), exist_ok=True)
    genes = defaultdict(dict)
    for t, (c, s, g, n, bt) in meta.items():
        genes[g][t] = tpm.get(t, 0.0)
    # BEERS2 accepts only ACGTN: an upper-cased copy with IUPAC codes set to N, shared by both haplotypes
    clean = os.path.join(out, "genome_acgtn.fa")
    if not os.path.exists(clean):
        keep = str.maketrans("acgtn", "ACGTN")
        with open(fa) as src, open(clean + ".tmp", "w") as dst:
            for line in src:
                dst.write(line if line[0] == ">" else re.sub(r"[^ACGTN\n]", "N", line.translate(keep)))
        os.rename(clean + ".tmp", clean)
    fa = clean
    for h in (1, 2):
        dst = os.path.join(sd, f"custom_genome_{h}.fa")
        if not os.path.exists(dst):
            os.symlink(fa, dst)
        open(os.path.join(sd, f"custom_genome_indels_{h}.txt"), "w").close()
        with open(os.path.join(sd, f"updated_annotation_{h}.txt"), "w") as a:
            a.write("#chrom\tstrand\ttxStart\ttxEnd\texonCount\texonStarts\texonEnds\ttranscriptID\tgeneID\tgeneSymbol\tbiotype\n")
            for t in sorted(meta, key=lambda t: (meta[t][0], min(ex[t]))):
                c, s, g, n, bt = meta[t]
                es = sorted(ex[t])
                a.write(f"{c}\t{s}\t{es[0][0]}\t{es[-1][1]}\t{len(es)}\t{','.join(str(x) for x, _ in es)}\t"
                        f"{','.join(str(y) for _, y in es)}\t{t}\t{g}\t{n}\t{bt}\n")
    with open(os.path.join(sd, "gene_quantifications.txt"), "w") as gq, \
            open(os.path.join(sd, "isoform_psi_value_quantifications.txt"), "w") as iq, \
            open(os.path.join(sd, "allelic_imbalance_quantifications.txt"), "w") as aq, \
            open(os.path.join(sd, "intron_quantifications.txt"), "w") as nq:
        gq.write("#gene_id\tcnt\n")
        iq.write("#gene_id\tisoform_psi_value\n")
        aq.write("#gene_id\t_1\t_2\n")
        nq.write("#gene_id\ttranscript_id\tchr\tstrand\ttranscript_intron_reads_FPK\tintron_reads_FPK\n")
        for g in sorted(genes):
            tot = sum(genes[g].values())
            gq.write(f"{g}\t{tot:.4f}\n")
            psi = ",".join(f"{t}:{(v / tot) if tot else 0}" for t, v in sorted(genes[g].items()))
            iq.write(f"{g}\t{psi}\n")
            aq.write(f"{g}\t0.5\t0.5\n")
            for t in sorted(genes[g]):
                c, s = meta[t][0], meta[t][1]
                nq.write(f"{g}\t{t}\t{c}\t{s}\t0.0\t{','.join('0' for _ in range(max(1, len(ex[t]) - 1)))}\n")
    cfg = yaml.safe_load(open(baby))
    cfg["seed"] = int(seed)
    cfg["output"].update({"output_fastq": True, "output_sam": True, "output_bam": False, "full_logs": False})
    gc = cfg["global_config"]
    gc["samples"] = {"1": gc["samples"]["1"]}
    gc["resources"]["reference_genome_fasta"] = fa
    lp = cfg["library_prep_pipeline"]
    lp["input"]["directory_path"] = os.path.join(out, "molecules")
    lp["input"]["from_distribution_data"] = {"1": {"num_packets": int(packets), "num_molecules_per_packet": int(mols),
                                                   "sample_data_directory": sd}}
    for st in cfg["sequence_pipeline"]["steps"]:
        if st["step_name"].startswith("sequence_by_synthesis"):
            st["parameters"]["read_length"] = 75
            st["parameters"]["paired_ends"] = True
    with open(os.path.join(out, "beers.config.yaml"), "w") as fh:
        yaml.safe_dump(cfg, fh, sort_keys=False)
    print(f"genes {len(genes)} transcripts {len(meta)} expressed {len(tpm)}")


if __name__ == "__main__":
    main()
