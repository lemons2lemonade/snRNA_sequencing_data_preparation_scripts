#!/usr/bin/env python3
import argparse, sys, os, re
import anndata as ad
import numpy as np

# scvelo brings in readers & utils
import scvelo as scv

def sanitize_sample(name: str) -> str:
    return re.sub(r'[^A-Za-z0-9_-]+', '_', name)

def read_loom(path: str, sample: str) -> ad.AnnData:
    # scv.read preserves spliced/unspliced/ambiguous in .layers from velocyto loom
    adata = scv.read(path, cache=False)
    # Standardize gene and cell ids
    # var: prefer 'Gene' if present, else keep index
    if 'Gene' in adata.var.columns:
        adata.var_names = adata.var['Gene'].astype(str)
    # keep gene ids if present (Accession in many velocyto looms)
    if 'Accession' in adata.var.columns and 'gene_ids' not in adata.var.columns:
        adata.var['gene_ids'] = adata.var['Accession'].astype(str)

    # obs: barcode + sample prefix to avoid collisions
    sample_safe = sanitize_sample(sample)
    adata.obs_names = [f"{barcode}-{sample_safe}" for barcode in adata.obs_names]

    # ensure uniqueness
    adata.var_names_make_unique()
    adata.obs_names_make_unique()

    # ensure layers exist
    for lyr in ['spliced','unspliced','ambiguous']:
        if lyr not in adata.layers:
            adata.layers[lyr] = None

    # annotate sample
    adata.obs['sample'] = sample_safe
    return adata

def parse_manifest(manifest_path: str):
    # expect one loom path per line
    looms = []
    with open(manifest_path) as fh:
        for line in fh:
            p = line.strip()
            if not p: 
                continue
            if not os.path.exists(p):
                print(f"[warn] Loom missing, skipping: {p}", file=sys.stderr)
                continue
            # guess sample from filename suffix added in the bash script (outs-<sample>)
            bn = os.path.basename(p)
            m = re.search(r'outs-([A-Za-z0-9_-]+).*\.loom$', bn)
            sample = m.group(1) if m else os.path.splitext(bn)[0]
            looms.append((p, sample))
    return looms

def main():
    ap = argparse.ArgumentParser(description="Merge velocyto looms → single h5ad with spliced/unspliced layers")
    ap.add_argument("--manifest", required=True, help="Path to loom_manifest.txt")
    ap.add_argument("--out", required=True, help="Output .h5ad path")
    ap.add_argument("--min_cells", type=int, default=3, help="Optional: drop genes detected in < min_cells (on spliced)")
    args = ap.parse_args()

    items = parse_manifest(args.manifest)
    if not items:
        print("No valid looms listed in manifest.", file=sys.stderr)
        sys.exit(2)

    adatas = []
    for lp, sample in items:
        print(f"Reading: {lp} (sample={sample})", file=sys.stderr)
        adatas.append(read_loom(lp, sample))

    # Align genes across samples (outer join), then fill missing layers with zeros
    A = ad.concat(adatas, axis=0, join='outer', merge='unique', label='batch', keys=[a.obs['sample'].unique()[0] for a in adatas])

    # Fill missing layers consistently with zeros (shape = X shape)
    n_obs, n_var = A.n_obs, A.n_vars
    def _zeros():
        return np.zeros((n_obs, n_var), dtype=A.X.dtype if hasattr(A.X, 'dtype') else np.float32)

    for lyr in ['spliced','unspliced','ambiguous']:
        if lyr not in A.layers or A.layers[lyr] is None:
            A.layers[lyr] = _zeros()
        else:
            # some blocks may be sparse; convert to CSR for consistency
            try:
                from scipy import sparse
                if not sparse.issparse(A.layers[lyr]):
                    pass
            except Exception:
                pass

    # Basic gene filtering (optional, on spliced if present else on X)
    if args.min_cells > 0:
        base = 'spliced' if 'spliced' in A.layers and A.layers['spliced'] is not None else None
        if base:
            import numpy as np
            gkeep = np.asarray((A.layers[base] > 0).sum(0)).ravel() >= args.min_cells
            A = A[:, gkeep].copy()
        else:
            import numpy as np
            gkeep = np.asarray((A.X > 0).sum(0)).ravel() >= args.min_cells
            A = A[:, gkeep].copy()

    # Store convenience count matrix
    if 'spliced' in A.layers and A.layers['spliced'] is not None:
        A.X = A.layers['spliced'].copy()

    # Save
    A.write(args.out)
    print(f"[ok] wrote {args.out} (cells={A.n_obs}, genes={A.n_vars})")

if __name__ == "__main__":
    main()
