## Preprocessing steps (R script)

The preprocessing step is the same as [PBMC_3K dataset from 10X Genomics by DCCA model](https://github.com/cmzuo11/DCCA/wiki/PBMC_3K-dataset-from-10X-Genomics-by-DCCA-model)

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
model_opts$num_factors = 10
train_opts             = get_default_training_options(mofa)
mofa                   = prepare_mofa( object           = mofa,
                                       model_options    = model_opts,
                                       training_options = train_opts )

mofa        = run_mofa(mofa) # run mofa
latent_data = get_factors(mofa, factors = "all", as.data.frame = FALSE) # get latent code for further visualization

clusters    = cluster_samples(mofa, k = 14 ) # predict cell clusters

#calculate ARI and NMI
library('aricode')
ARI(Seurat_obj[["Cell_type"]], clusters$cluster) 
NMI(Seurat_obj[["Cell_type"]], clusters$cluster)

#impute two-omics data
mofa            = impute(mofa,views = "all", groups = "all", factors = "all", add_intercept = TRUE)
RNA_imputation  = mofa@imputed_data$RNA$group1$mean
ATAC_imputation = mofa@imputed_data$ATAC$group1$mean
  
save(mofa, file = "CellMixture_mofa2.RData" ) # save model to reproduce results

``` 

## Run scAI model (R script)

#### 1. Install scAI based on [instructions](https://github.com/sqjin/scAI) 

#### 2. Run scAI model with the following code:

```
library(scAI)
library(dplyr)
library(cowplot)
library("reticulate")
library("doParallel")
library("SMUT")
library("Rcpp")
library("RcppArmadillo")
library("RcppEigen")
library("ggplot2")

# After installing scAI, I have an error regarding matrix multiply. scAI works when using the following code. 
If you don't have an error, please don't perform it

sourceCpp("./Utilities/matrix_multiplication.cpp")

data      = list(RNA = scRNA_data[match(HVGs, row.names(scRNA_data)),], 
                 ATAC = scATAC_data[match(nearby_loci, row.names(scATAC_data)),])
scAI_outs = create_scAIobject(raw.data = data, do.sparse = F)

# filter out some cells and features for each dataset
scAI_outs = preprocessing(scAI_outs, assay = list("RNA"), minFeatures = 10, minCells = 10, 
                          minCounts = NULL, maxCounts = NULL, libararyflag = TRUE, logNormalize = TRUE)
scAI_outs = preprocessing(scAI_outs, assay = list("ATAC"), minFeatures = 3, minCells = 3, 
                          minCounts = NULL, maxCounts = NULL, libararyflag = FALSE, logNormalize = FALSE)
scAI_outs@var.features[[1]] = row.names(scAI_outs@norm.data[[1]])
scAI_outs@var.features[[2]] = row.names(scAI_outs@norm.data[[2]])
used_data1 = scAI_outs@raw.data[[1]][match(scAI_outs@var.features[[1]], row.names(scAI_outs@raw.data[[1]])),]
used_data2 = scAI_outs@raw.data[[2]][match(scAI_outs@var.features[[2]], row.names(scAI_outs@raw.data[[2]])),]

# run scAI
scAI_outs  = run_scAI(scAI_outs, K = 10, do.fast = TRUE, hvg.use1 = TRUE, hvg.use2 = TRUE) 

# predict cell clusters
Clusterss  = identify_Clusters(scAI_outs, K = 14 )  

# aggregated scATAC-seq data
scAI_outs = getAggregatedData(scAI_outs, group = Clusterss)
atac_agrr = scAI_outs@agg.data 

# latent features for further visualization
latent_matrix = t(scAI_outs@fit$H) 
scAI_outs = reducedDims(scAI_outs, method = "umap", dim.use = NULL)

save(scAI_outs, file = "CellMixture_scAI.RData" ) # save model to reproduce results
```

## Run scMVAE-PoE model (Python script)

#### 1. Install scMVAE based on [instructions](https://github.com/cmzuo11/scMVAE) 

#### 2. Run scMVAE-PoE model with the following code:

```
# creat neural network for scMVAE-PoE
model  = scMVAE_POE ( encoder_1       = [Nfeature, 128], hidden_1        = 128, 
		      Z_DIMS          = 10,              decoder_share   = [128],
		      share_hidden    = 10,              decoder_1       = [10, 128], 
		      hidden_2        = 128,             encoder_l       = [ Nfeature, 128 ],
		      hidden3         = 128,             encoder_2       = [Nfeature1, 5000, 2500, 1000, 128], 
		      hidden_4        = 128,             encoder_l1      = [Nfeature1, 128], 
		      hidden3_1       = 128,             decoder_2       = [10, 128],
		      hidden_5        = 128,             drop_rate       = 0.1, 
		      log_variational = True,            Type            = "ZINB", 
		      device          = device,          n_centroids     = 14, 
		      penality        = "GMM",           model           = 0  )

# model training
train( args, adata, infer_data, model, train_index, test_index, lib_mean, lib_var, 
       lib_mean1, lib_var1, adata.obs['Group'], 0.0001, 1, "ZINB", "ZINB", device, 
       scale_factor = 4 )

# save model
save_checkpoint(model, "PoE_pbmc.pth.tar")

# load model to reproduce the result
load_checkpoint( './PoE_cell.pth.tar', model, device)

# get the training results
latent_z, recon_x1, norm_x1, recon_x_2, norm_x2 = model.Denoise_batch(total_loader) # latent_z for the joint-learning features

```
