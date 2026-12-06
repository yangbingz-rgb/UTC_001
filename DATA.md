# Input data layout

No data files are stored in this repository. Download them and place them as shown.

## 1. Primary dataset (GEO GSE350560)

Three 10x Genomics libraries (N, C, LC), Cell Ranger 7.1.0, mm10:

```
<DATA_ROOT>/N/sample_filtered_feature_bc_matrix/{barcodes,features,matrix}.tsv.gz
<DATA_ROOT>/C/sample_filtered_feature_bc_matrix/{barcodes,features,matrix}.tsv.gz
<DATA_ROOT>/LC/sample_filtered_feature_bc_matrix/{barcodes,features,matrix}.tsv.gz
```

TCR (V(D)J):

```
<DATA_ROOT>/vdj_t/{N,C,LC}/filtered_contig_annotations.csv
```

velocyto loom files:

```
<DATA_ROOT>/<group>/velocyto_<group>/*.loom
```

## 2. External reference (GEO GSE234875)

```
<DATA_ROOT>/reference/mc38_gse234875/18913X{1,2,3,4}/{barcodes,features,matrix}.tsv.gz
```

## 3. Annotation resources

- ImmGen: celldex ImmGenData()
- Mouse-to-human orthologues: mouse_human_orthologs.tsv (script 01_preprocessing/02)
- Optional first pass: scGPT human checkpoint (data/models/scGPT_human)

## 4. Outputs

Scripts write intermediate .h5ad / .rds files next to the data. Intermediates total roughly
30-50 GB; a full run from FASTQ needs about 200 GB.

## 5. Editing paths

Change the path constants at the top of each script (BASE, DATA, OUT, IN_H5AD), for example:

```
BASE = Path(r"C:\RNA seq projects\LACO_exp1")
```

