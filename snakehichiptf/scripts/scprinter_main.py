import os
import subprocess


def _visible_gpu_ids(max_gpus=2):
    """IDs of the GPUs this run may use (at most max_gpus): the GPUs given in CUDA_VISIBLE_DEVICES by the user or the
    job scheduler, otherwise the GPUs with the least memory in use according to nvidia-smi."""
    env = os.environ.get("CUDA_VISIBLE_DEVICES", "").strip()
    if env:
        return [g.strip() for g in env.split(",") if g.strip()][:max_gpus]
    try:
        lines = subprocess.check_output(
            ["nvidia-smi", "--query-gpu=index,memory.used", "--format=csv,noheader,nounits"],
            stderr=subprocess.DEVNULL).decode().strip().splitlines()
        gpus = sorted((int(mem.strip()), idx.strip()) for idx, mem in (line.split(",") for line in lines))
        return [g[1] for g in gpus][:max_gpus] or ["0"]
    except Exception:
        return ["0"]


# Set before torch is imported. Training runs in subprocesses that receive one of these IDs in their own
# CUDA_VISIBLE_DEVICES; TFBS inference runs with the device ordinal (0, 1) within this list.
GPU_IDS = _visible_gpu_ids()
os.environ["CUDA_VISIBLE_DEVICES"] = ",".join(GPU_IDS)
import torch
import pooch
import scprinter as scp
import pandas as pd
import seaborn as sns
import matplotlib.pyplot as plt
import time
import numpy as np
import pickle
import matplotlib as mpl
mpl.rcParams['pdf.fonttype'] = 42
from scanpy.plotting.palettes import zeileis_28
import pyranges as pr
from tqdm.contrib.concurrent import *
from tqdm.auto import *
import anndata
import scanpy as sc
import json
import csv
import re
from sklearn.preprocessing import OneHotEncoder
import glob
import argparse
import sys
import snapatac2 as snap
import pyBigWig as pw
from pathlib import Path
import shutil
import subprocess
from concurrent.futures import ThreadPoolExecutor, as_completed
import gzip


# ---- Patch scPrinter shift_detection gzip reading (no upstream edits) ----
def patch_scprinter_shift_detection_read_csv():
    try:
        import scprinter.shift_detection as _sd
        import pandas as pd
        import os
        from pathlib import Path

        if getattr(pd.read_csv, "_snakehichiptf_patched", False):
            return

        _orig_read_csv = pd.read_csv

        def _patched_read_csv(filepath_or_buffer, *args, **kwargs):
            is_pathlike = isinstance(filepath_or_buffer, (str, os.PathLike, Path))
            if is_pathlike:
                p = os.fspath(filepath_or_buffer)
                if p.endswith((".gz", ".bgz")):
                    kwargs = dict(kwargs)
                    kwargs.setdefault("compression", "gzip")
                    kwargs.setdefault("engine", "c")

            return _orig_read_csv(filepath_or_buffer, *args, **kwargs)

        _patched_read_csv._snakehichiptf_patched = True

        pd.read_csv = _patched_read_csv
        _sd.pd.read_csv = _patched_read_csv

        print("[INFO] Patched pandas.read_csv + scprinter.shift_detection.pd.read_csv for .gz/.bgz")
    except Exception as e:
        print(f"[WARN] Failed to patch scprinter shift_detection read_csv: {e}")
# ------------------------------------------------------------------------

def choose_split(peaks_bed, default_split):
    """Chromosome split of the peaks into training, validation and test sets for seq2PRINT.
    seq2PRINT holds out whole chromosomes (scPrinter default: fold 0 of the genome). If the data cover only a few
    chromosomes (e.g. the bundled test data, chr21 and chr22), one of these sets is empty and training fails; the
    chromosome with the fewest peaks is then used for validation and test and the others for training.
    Returns None when the default split can be used."""
    counts = pd.read_csv(peaks_bed, sep="\t", header=None, usecols=[0])[0].astype(str).value_counts()
    present = set(counts.index)
    if all(present & set(default_split[k]) for k in ("train", "valid", "test")):
        return None
    if len(counts) < 2:
        sys.exit("[ERROR] seq2PRINT needs peaks on at least two chromosomes (one for training, one for validation); "
                 "found peaks only on " + ", ".join(counts.index))
    held = counts.index[-1]
    split = {"train": [c for c in counts.index if c != held], "valid": [held], "test": [held]}
    print(f"[INFO] The default chromosome split of seq2PRINT leaves a set without peaks; using training = "
          f"{','.join(split['train'])}, validation = test = {held}")
    return split


# Patch SnapATAC2 TSSe
def _dummy_tsse(adata, gene_anno):
    return np.zeros(adata.n_obs, dtype=float)
snap.metrics.tsse = _dummy_tsse

def exists_nonempty(path: str) -> bool:
    p = Path(path)
    return p.is_file() and p.stat().st_size > 0

# ====================== ROBUST fetch_bw (fixes "Invalid interval bounds!") ======================
def fetch_bw(args):
    import pyBigWig as pw
    import numpy as np
    from tqdm import tqdm
    
    TFBS, bw_path, genome = args
    
    # Motif sites from scPrinter (always use "chr" prefix)
    motif_chroms = np.array(TFBS["chrom"])
    starts = np.array(TFBS["start"])
    ends = np.array(TFBS["end"])
    
    res_all = {}
    with pw.open(bw_path) as f:
        bw_chroms = f.chroms()  # Get actual chromosome names in this bigWig
        
        if bw_chroms is None:
            print(f"[WARN] BigWig {bw_path} has no chromosomes — returning NaN for all sites")
            return [np.nan] * len(TFBS)
        
        # Detect if this bigWig uses "chr" prefix
        has_chr = any(k.startswith("chr") for k in bw_chroms.keys())
        
        # Pre-load full chromosome signals
        for bw_chrom, length in tqdm(bw_chroms.items(), desc=f"Loading chroms from {os.path.basename(bw_path)}", leave=False):
            # Skip non-standard or unwanted contigs
            if bw_chrom in ["chrY", "Y"] or bw_chrom.startswith(("chrUn_", "random", "EBV", "chrEBV", "alt", "fix")):
                continue
            try:
                signal = f.values(bw_chrom, 0, length, numpy=True)
                res_all[bw_chrom] = signal
            except RuntimeError as e:
                print(f"[WARN] Failed to read {bw_chrom} from {bw_path}: {e}")
                continue
    
    # Extract mean signal for each motif site
    vs = []
    for chrom, start, end in zip(tqdm(motif_chroms, desc="Extracting TFBS signals", mininterval=1), starts, ends):
        # Primary attempt: direct match
        key = chrom
        if key not in res_all:
            # Fallback: toggle "chr" prefix based on bigWig style
            if has_chr and not chrom.startswith("chr"):
                key = "chr" + chrom
            elif not has_chr and chrom.startswith("chr"):
                key = chrom[3:]  # remove "chr"
        
        if key in res_all:
            segment = res_all[key][start:end]
            vs.append(np.nanmean(segment))
        else:
            vs.append(np.nan)  # Motif on scaffold/unmapped chrom
    
    return vs
# ===============================================================================================

def select_regions_with_footprints(peaks_bed, footprints_bed, out_bed, n_regions=10):
    peaks = pd.read_csv(peaks_bed, sep="\t", header=None, usecols=[0,1,2], names=["chrom","start","end"])
    footprints = pd.read_csv(footprints_bed, sep="\t", header=None, usecols=[0,1,2], names=["chrom","start","end"])
    peaks_pr = pr.PyRanges(peaks)
    fp_pr = pr.PyRanges(footprints)
    overlapped = peaks_pr.join(fp_pr)
    if len(overlapped) == 0:
        raise ValueError(f"No overlap between {peaks_bed} and {footprints_bed}.")
    df = overlapped.df[["Chromosome", "Start", "End"]].drop_duplicates()
    df = df.sort_values(["Chromosome", "Start", "End"])
    selected = df.head(n_regions)
    selected.to_csv(out_bed, sep="\t", header=False, index=False)

def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--main_dir", required=True)
    parser.add_argument("--entity", required=True)
    parser.add_argument("--project", default="scPrinter_ATAC")
    parser.add_argument("--regions_bed", default=None)
    parser.add_argument("--footprints_bed", default=None)
    parser.add_argument("--n_regions", type=int, default=10)
    parser.add_argument("--resume", action="store_true")
    args = parser.parse_args()

    main_dir = args.main_dir
    entity = args.entity
    project = args.project
    regions_bed_arg = args.regions_bed
    footprints_bed = args.footprints_bed
    n_regions = args.n_regions

    work_dir = os.path.join(main_dir, "seq2print")
    os.makedirs(work_dir, exist_ok=True)

    frag_dir = f"{main_dir}/fragments"
    os.makedirs(frag_dir, exist_ok=True)

    # only the fragment files themselves, not their tabix indexes (*.tsv.gz.tbi, written when the input is a BAM file)
    frag_files = sorted([os.path.join(frag_dir, f) for f in os.listdir(frag_dir) if re.search(r"_fragments\.tsv\.gz$", f)])
    samples = [os.path.basename(f).replace("_fragments.tsv.gz", "") for f in frag_files]

    gpu_ids = GPU_IDS
    print(f"[INFO] Using GPUs: {gpu_ids}")

    # Import fragments
    printer = scp.pp.import_fragments(
        path_to_frags=frag_files,
        barcodes=[None] * len(frag_files),
        savename=os.path.join(work_dir, "ATAC_scprinter.h5ad"),
        genome=scp.genome.hg38,
        min_num_fragments=1000,
        min_tsse=7,
        sorted_by_barcode=False,
        low_memory=False,
    )

    # Call peaks
    cleaned_peaks_path = os.path.join(work_dir, "seq2print_cleaned_narrowPeak.bed")
    if args.resume and exists_nonempty(cleaned_peaks_path):
        print(f"[INFO] Resume: reusing cleaned peaks bed")
    else:
        scp.pp.call_peaks(printer=printer, frag_file=frag_files, cell_grouping=[None], group_names=["all"], preset="seq2PRINT", overwrite=False)
        pd.DataFrame(printer.uns["peak_calling"]["all_cleaned"][:]).to_csv(cleaned_peaks_path, sep="\t", header=False, index=False)

    chromvar_regions_path = os.path.join(work_dir, "regions.bed")
    if args.resume and exists_nonempty(chromvar_regions_path):
        print(f"[INFO] Resume: reusing chromvar regions bed")
    else:
        scp.pp.call_peaks(printer=printer, frag_file=frag_files, cell_grouping=[None], group_names=["chromvar_all"], preset="chromvar", overwrite=False)
        pd.DataFrame(printer.uns["peak_calling"]["chromvar_all_cleaned"][:]).to_csv(chromvar_regions_path, sep="\t", header=False, index=False)

    # Peak matrix and filtering
    adata = scp.pp.make_peak_matrix(printer, regions=chromvar_regions_path, region_width=300, sparse=True)
    adata.write(os.path.join(work_dir, "cell_peak.h5ad"))

    regions = pd.read_csv(chromvar_regions_path, sep="\t", header=None)
    adata = anndata.read_h5ad(os.path.join(work_dir, "cell_peak.h5ad"))
    peak_depth = np.array(np.sum(adata.X, axis=0)).squeeze()
    regions_filt = regions.iloc[np.where(peak_depth > 200)[0], :]
    # Low-depth data (e.g. the bundled test data, ~200,000 reads per chromosome) have few or no regions with more
    # than 200 fragments; then the MIN_REGIONS regions with the most fragments are used.
    MIN_REGIONS = 1000
    if len(regions_filt) < MIN_REGIONS:
        deepest = np.argsort(-peak_depth.astype(np.int64), kind="stable")[:MIN_REGIONS]   # counts may be unsigned
        deepest = np.sort(deepest[peak_depth[deepest] > 0])
        print(f"[INFO] Only {len(regions_filt)} regions have > 200 fragments; using the {len(deepest)} regions with the "
              f"most fragments (>= {int(peak_depth[deepest].min()) if len(deepest) else 0}) for TFBS inference")
        regions_filt = regions.iloc[deepest, :]
    if len(regions_filt) == 0:
        printer.close()
        sys.exit("[ERROR] No accessible regions with fragments were found for TFBS inference.")

    # OOM protection: limit number of regions
    MAX_REGIONS = 30000  # Adjust this value if needed
    if len(regions_filt) > MAX_REGIONS:
        print(f"[INFO] Limiting regions from {len(regions_filt)} to {MAX_REGIONS} to prevent GPU OOM")
        regions_filt = regions_filt.head(MAX_REGIONS)

    regions_filt_path = os.path.join(work_dir, "regions_filt.bed")
    regions_filt.to_csv(regions_filt_path, sep="\t", header=False, index=False)

    split = choose_split(cleaned_peaks_path, printer.genome.splits[0])

    # seq2PRINT training and TFBS inference run on CUDA only (scPrinter calls .cuda()); stop with a clear message
    # instead of writing placeholder outputs when no GPU is visible
    if not torch.cuda.is_available():
        printer.close()
        sys.exit("[ERROR] scPrinter seq2PRINT model training requires an NVIDIA GPU, but torch.cuda.is_available() is "
                 "False on this machine. Fragments, peaks and the peak matrix are saved in " + work_dir +
                 "; rerun TFscprinter on a GPU node (completed steps are reused).")

    # Train seq2PRINT models
    bulk_barcodes = np.array(printer.obs_names)
    configs_dir = os.path.join(work_dir, "configs")
    os.makedirs(configs_dir, exist_ok=True)
    region_filename_for_model = os.path.basename(cleaned_peaks_path)
    os.makedirs(os.path.join(work_dir, "temp"), exist_ok=True)
    os.makedirs(os.path.join(work_dir, "model"), exist_ok=True)

    model_path_dict = {}
    failed_samples = []
    train_items = []

    for i, sample in enumerate(samples):
        existing_pattern = os.path.join(work_dir, "model", f"ATAC_{sample}*.pt")
        existing_models = glob.glob(existing_pattern)
        if args.resume and existing_models:
            print(f"[INFO] Found existing model for {sample}, skipping training")
            model_path_dict[sample] = existing_models[0]
            continue
        train_items.append((i, sample))

    if train_items:
        max_workers = min(len(gpu_ids), len(train_items))
        with ThreadPoolExecutor(max_workers=max_workers) as executor:
            futures = {}
            for i, sample in train_items:
                gpu = gpu_ids[i % len(gpu_ids)]
                cfg_path = os.path.join(configs_dir, f"ATAC_{sample}_fold0.JSON")
                if os.path.exists(cfg_path):
                    os.remove(cfg_path)
                scp.tl.seq_model_config(
                    printer=printer,
                    region_path=region_filename_for_model,
                    cell_grouping=[bulk_barcodes],
                    group_names=[sample],
                    genome=printer.genome,
                    fold=0,
                    overwrite_bigwig=False,
                    model_name="ATAC_" + sample,
                    additional_config={
                        "notes": "NPC bulk per-sample",
                        "tags": ["ATAC", sample],
                        "entity": entity,
                        "project": project,
                        **({"split": split} if split else {}),   # see choose_split()
                    },
                    config_save_path=cfg_path,
                )
                # ===== PATCH signals PATH =====
                with open(cfg_path) as f:
                    cfg = json.load(f)
                sig = cfg.get("signals")
                prefix = work_dir.rstrip("/") + "/"
                if isinstance(sig, str) and sig.startswith(prefix):
                    cfg["signals"] = sig[len(prefix):]
                with open(cfg_path, "w") as f:
                    json.dump(cfg, f, indent=2)
                sample_temp_dir = os.path.join(work_dir, "temp", f"train_{sample}")
                os.makedirs(sample_temp_dir, exist_ok=True)
                fut = executor.submit(
                    scp.tl.launch_seq2print,
                    model_config_path=cfg_path,
                    temp_dir=sample_temp_dir,
                    model_dir=os.path.join(work_dir, "model"),
                    data_dir=work_dir,
                    gpus=gpu,
                    verbose=True,
                    launch=True,
                )
                futures[fut] = sample
            for fut in as_completed(futures):
                sample = futures[fut]
                try:
                    fut.result()
                except Exception as e:
                    print(f"[WARN] Training failed for {sample}: {e}")
                    failed_samples.append(sample)
                    continue
                pattern = os.path.join(work_dir, "model", f"ATAC_{sample}*.pt")
                candidates = glob.glob(pattern)
                if candidates:
                    model_path_dict[sample] = candidates[0]
                else:
                    failed_samples.append(sample)

    if not model_path_dict:
        printer.close()
        sys.exit("[ERROR] No seq2PRINT model was trained (failed samples: " + ", ".join(failed_samples) +
                 "); see the training output above.")

    # Region selection for visualization
    if regions_bed_arg and regions_bed_arg.strip():
        regions_test_path = regions_bed_arg
    else:
        regions_test_path = os.path.join(work_dir, "regions_test.bed")
        if footprints_bed and footprints_bed.strip():
            select_regions_with_footprints(cleaned_peaks_path, footprints_bed, regions_test_path, n_regions)
        else:
            pd.read_csv(cleaned_peaks_path, sep="\t", header=None).head(n_regions).to_csv(regions_test_path, sep="\t", header=False, index=False)

    # TFBS inference
    torch.cuda.empty_cache()

    def get_tfbs_bigwig_path(sample):
        return os.path.join(work_dir, f"tfbs_{sample}", f"{sample}_TFBS.bigwig")

    tfbs_bw_dict = {s: get_tfbs_bigwig_path(s) for s in model_path_dict}

    items_to_process = [(s, p) for s, p in tfbs_bw_dict.items() if not (args.resume and exists_nonempty(p))]

    if items_to_process:
        max_workers = min(len(gpu_ids), len(items_to_process))
        with ThreadPoolExecutor(max_workers=max_workers) as executor:
            futures = {}
            for i, (sample, bw_path) in enumerate(items_to_process):
                gpu = str(i % len(gpu_ids))   # device ordinal within CUDA_VISIBLE_DEVICES (set at the top)
                sample_work_dir = os.path.join(work_dir, f"tfbs_{sample}")
                os.makedirs(sample_work_dir, exist_ok=True)
                sample_dummy_tfbs = os.path.join(sample_work_dir, "dummy_TFBS.bigwig")
                lora_config = json.load(open(os.path.join(configs_dir, f"ATAC_{sample}_fold0.JSON")))
                fut = executor.submit(
                    scp.tl.seq_tfbs_seq2print,
                    seq_attr_count=None,
                    seq_attr_footprint=None,
                    genome=printer.genome,
                    region_path=regions_filt_path,
                    gpus=gpu,
                    model_type="seq2print",
                    model_path=model_path_dict[sample],
                    lora_config=lora_config,
                    group_names=[sample],
                    verbose=True,
                    launch=True,
                    return_adata=False,
                    overwrite_seqattr=True,
                    post_normalize=True,
                    save_key=sample,
                    save_path=sample_work_dir,
                )
                futures[fut] = (sample, bw_path, sample_dummy_tfbs)
            tfbs_failed = []
            for fut in as_completed(futures):
                sample, bw_path, sample_dummy_tfbs = futures[fut]
                try:
                    fut.result()
                except Exception as e:
                    print(f"[ERROR] TFBS inference failed for {sample}: {e}")
                    import traceback
                    traceback.print_exc()
                    tfbs_failed.append(sample)
                    continue
                # scPrinter writes <save_path>/<group name>_TFBS.bigwig, i.e. bw_path; older versions wrote
                # dummy_TFBS.bigwig. scPrinter only prints a message when its TFBS subprocess fails, so check the file.
                if not exists_nonempty(bw_path) and exists_nonempty(sample_dummy_tfbs):
                    shutil.copy2(sample_dummy_tfbs, bw_path)
                if not exists_nonempty(bw_path):
                    print(f"[ERROR] TFBS inference for {sample} did not write {bw_path}")
                    tfbs_failed.append(sample)
                    continue
                print(f"[INFO] TFBS bigwig for {sample}: {bw_path}")
        if tfbs_failed:
            printer.close()
            sys.exit("[ERROR] TFBS inference failed for " + ", ".join(tfbs_failed) + "; see the messages above. "
                     "Trained models are kept and reused when TFscprinter is run again.")

    # Motif scanning and scores
    TFBS_scores_path = os.path.join(work_dir, "TFBS_scores.csv")
    if args.resume and exists_nonempty(TFBS_scores_path):
        print("[INFO] Loading existing TFBS_scores.csv")
        TFBS_scores = pd.read_csv(TFBS_scores_path)
    else:
        print("[INFO] Running motif scanning and TFBS signal extraction")
        # scp.motifs.FigR_Human_Motifs() fails with scPrinter 3cb30bb: Motifs() applies the name function twice and
        # figr_motif_name() cannot split a name that was already shortened (IndexError). Same motifs and names, with a
        # name function that leaves shortened names unchanged.
        def figr_name_once(name):
            return name.split("_")[2] if re.match(r"^ENSG\d+_LINE\d+_", name) else name
        motifs = scp.motifs.Motifs(scp.datasets.FigR_motifs_human, printer.genome.fetch_fa(), [0.25]*4,
                                   motif_name_func=figr_name_once)
        motifs.prep_scanner()
        motif_sites = pd.DataFrame(motifs.scan_motif(regions_filt, verbose=True, clean=True))
        motif_sites.iloc[:, 2] = motif_sites.iloc[:, 1] + motif_sites.iloc[:, 8]
        motif_sites.iloc[:, 1] = motif_sites.iloc[:, 1] + motif_sites.iloc[:, 7]
        motif_sites = motif_sites.iloc[:, [0,1,2,4]]
        motif_sites.columns = ["chrom","start","end","TF"]
        
        # Prepare arguments: [motif_sites_df, bigwig_path, genome]
        args_bw = [[motif_sites, tfbs_bw_dict[s], printer.genome] for s in model_path_dict]
        
        import multiprocessing as mp
        with mp.Pool(4) as pool:
            scores_list = list(pool.imap(fetch_bw, args_bw))
        
        scores_df = pd.DataFrame(np.array(scores_list).T, columns=[f"TFBS_{s}" for s in model_path_dict])
        TFBS_scores = pd.concat([motif_sites.reset_index(drop=True), scores_df], axis=1)
        TFBS_scores.to_csv(TFBS_scores_path, index=False)
        print(f"[INFO] Saved TFBS_scores.csv with {len(TFBS_scores)} motif instances")

    # Scatter plots
    TFBS_scatter_path = os.path.join(work_dir, "TFBS_scatter.png")
    if not (args.resume and exists_nonempty(TFBS_scatter_path)):
        if len(model_path_dict) >= 2:
            s1, s2 = list(model_path_dict.keys())[:2]
            fig, ax = plt.subplots(2,2, figsize=(7,6))
            for idx, tf in enumerate(["CTCF", "SPI1", "KLF1", "RUNX3"]):
                sub = TFBS_scores[TFBS_scores.TF == tf]
                r, c = divmod(idx, 2)
                ax[r][c].scatter(sub[f"TFBS_{s1}"], sub[f"TFBS_{s2}"], s=0.01)
                ax[r][c].set_xlabel(s1)
                ax[r][c].set_ylabel(s2)
                ax[r][c].set_title(tf)
            plt.tight_layout()
            plt.savefig(TFBS_scatter_path, dpi=300)
            plt.close()
        else:
            plt.figure(figsize=(4,3))
            plt.text(0.5, 0.5, "Only one sample", ha="center", va="center")
            plt.axis("off")
            plt.savefig(TFBS_scatter_path, dpi=150)
            plt.close()

    printer.close()

if __name__ == "__main__":
    import multiprocessing
    multiprocessing.freeze_support()
    main()
