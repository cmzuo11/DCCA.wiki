## Preprocessing steps (R script)

The preprocessing step is the same as [cellMix dataset from SNARE seq technology by DCCA model](https://github.com/cmzuo11/DCCA/wiki/cellMix-dataset-from-SNARE-seq-technology-by-DCCA-model)

## Run MOFA+ model (R script)

#### 1. Install MOFA+ based on [instructions](https://biofam.github.io/MOFA2/installation.html) 

#### 2. Run MOFA+ model with the following code:

```
library('MOFA2')
library('Seurat')

rna_norm  = Normalized_data_by_seurat(scRNA_data[match(HVGs, row.names(scRNA_data)),])
atac_data = scATAC_data[match(nearby_loci, row.names(scATAC_data)),]
doubleExp = list("RNA" = rna_norm, "ATAC" = atac_data)

# parameters setting
mofa                   = create_mofa(doubleExp)
model_opts             = get_default_model_options(mofa)
model_opts$num_factors = 4
train_opts             = get_default_training_options(mofa)
mofa                   = prepare_mofa( object           = mofa,
                                       model_options    = model_opts,
                                       training_options = train_opts )

mofa        = run_mofa(mofa) # run mofa
latent_data = get_factors(mofa, factors = "all", as.data.frame = FALSE) # get latent code for further visualization

clusters    = cluster_samples(mofa, k = 4 ) # predict cell clusters

#calculate ARI and NMI
library('aricode')
ARI(Seurat_obj[["Cell_type"]], clusters$cluster) 
NMI(Seurat_obj[["Cell_type"]], clusters$cluster)

#impute two-omics data
mofa            = impute(mofa,views = "all", groups = "all", factors = "all", add_intercept = TRUE)
RNA_imputation  = mofa@imputed_data$RNA$group1$mean
ATAC_imputation = mofa@imputed_data$ATAC$group1$mean
  
save(mofa, file = "CellMixture_mofa2.RData" ) # save model for reproduce results

``` 
