# Empirical Parameter Fitting (`fit/`)

`pulsar-sim` ships calibrated analytical presets (`sr`, `ont-drna`, `ont-cdna`, `hifi`) in `sim-core` so the simulator runs out-of-the-box with zero external data dependencies.

To re-fit parameters from an arbitrary empirical BAM/FASTQ dataset (e.g., Geuvadis `ERR188383` or SG-NEx `Hct116` directRNA / directcDNA):

1. Activate the reproducible `pixi` environment:
   ```bash
   pixi install
   pixi shell
   ```
2. Extract empirical summary quantiles and error rates:
   - **Fragment / Read length:** Log-normal $(\mu, \sigma)$ or Normal $(\mu, \sigma)$ fit over primary concordant alignments (`FLAG & 0x904 == 0`).
   - **3'→5' Truncation (ONT dRNA):** Empirical hazard / KDE quantiles of $1 - L_{\text{aligned}} / L_{\text{tx}}$ anchored at the annotated 3' poly(A) site.
   - **Base quality & substitution/indel rates:** Per-cycle / per-k-mer rates from `MD` and `CIGAR` (`M/I/D/N/S`) operations outside known `dbSNP`/`GIAB` variant sites.
   - **Homopolymer contraction/expansion:** Conditional indel length distribution stratified by reference run length $k \in \{4, 5, \dots, 10\}$.
3. Write the resulting parameters into a `sim.toml` file and verify realism gates via:
   ```bash
   cargo run --release -- realism --mode <mode> --real-bam <real.bam> --fasta <ref.fa.gz> --sim-dir <sim_out>
   ```
