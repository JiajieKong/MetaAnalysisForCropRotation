add.covariates <- function(data_df, seed.num = 94703){
  
  set.seed(seed.num)
  
  C.1 <- as.matrix(dplyr::select(data_df,
                                 tmmn_3,
                                 tmmn_4,
                                 tmmn_5,
                                 tmmx_3,
                                 tmmx_4,
                                 tmmx_5,
                                 pr_3,
                                 pr_4,
                                 pr_5,
                                 soil_3,
                                 soil_4,
                                 soil_5))
  
  C.2 <- as.matrix(dplyr::select(data_df,
                                 pr_6,
                                 pr_7,
                                 pr_8,
                                 soil_6,
                                 soil_7,
                                 soil_8,
                                 def_6,
                                 def_7,
                                 def_8))
  
  C.3 <- as.matrix(dplyr::select(data_df,
                                 tmmn_6,
                                 tmmn_7,
                                 tmmn_8,
                                 tmmx_6,
                                 tmmx_7,
                                 tmmx_8,
                                 vpd_6,
                                 vpd_7,
                                 vpd_8,
                                 cGDD_6m,
                                 cGDD_7m,
                                 cGDD_8m))
  
  C.4 <- as.matrix(dplyr::select(data_df,
                                 rootznaws_mean,
                                 soc0_100_mean))
  
  
  pc.1 <- prcomp(C.1, center = TRUE, scale. = TRUE) 
  pc.2 <- prcomp(C.2, center = TRUE, scale. = TRUE)
  pc.3 <- prcomp(C.3, center = TRUE, scale. = TRUE)
  pc.4 <- prcomp(C.4, center = TRUE, scale. = TRUE)
  
  print(pc.1[[1]]^2/sum(pc.1[[1]]^2))
  print(pc.2[[1]]^2/sum(pc.2[[1]]^2))
  print(pc.3[[1]]^2/sum(pc.3[[1]]^2))
  print(pc.4[[1]]^2/sum(pc.4[[1]]^2))
  

#  [1] 0.339586419 0.174543585 0.134684864 0.086165519 0.062166480 0.055929519
#  [7] 0.051740250 0.034003524 0.022085756 0.016720899 0.013148359 0.009224827

  # [1] 0.41733358 0.16843117 0.12775611 0.10461804 0.07495309 0.04097436 0.02691636
  # [8] 0.02484229 0.01417500
  # 
  # [1] 0.432559330 0.163302251 0.152924602 0.063722393 0.056231475 0.036417294
  # [7] 0.031577755 0.024495403 0.018274836 0.014106240 0.003879784 0.002508638
  # 
  # [1] 0.674058 0.325942
  
  
  colnames(pc.1$x) <- paste('PC.W', 1:dim(pc.1$x)[2], sep = '')
  colnames(pc.2$x) <- paste('PC.U', 1:dim(pc.2$x)[2], sep = '')
  colnames(pc.3$x) <- paste('PC.D', 1:dim(pc.3$x)[2], sep = '')
  colnames(pc.4$x) <- paste('PC.S', 1:dim(pc.4$x)[2], sep = '')
  
  pc.i <- cbind(pc.1$x[,1] * pc.2$x[,1],
                pc.2$x[,1] * pc.3$x[,1],
                pc.1$x[,1] * data_df$nccpi3corn_mean,
                pc.2$x[,1] * data_df$nccpi3corn_mean,
                pc.3$x[,1] * data_df$nccpi3corn_mean,
                pc.1$x[,1] * data_df$treatment,
                pc.2$x[,1] * data_df$treatment,
                pc.3$x[,1] * data_df$treatment)
  
  colnames(pc.i) <- c('PC.1xPC.2',
                      'PC.2xPC.3',
                      'PC.1xNCCPI',
                      'PC.2xNCCPI',
                      'PC.3xNCCPI',
                      'PC.1xTRT',
                      'PC.2xTRT',
                      'PC.3xTRT')

  
  data_df <- cbind(data_df, 
                   pc.1$x, 
                   pc.2$x, 
                   pc.3$x, 
                   pc.4$x,
                   pc.i)
  
  return(data_df)
}
