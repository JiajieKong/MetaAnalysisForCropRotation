#datahub berkeley
rm(list=ls())
library(cowplot)
library(tidyverse)
library(ggplot2)
library(mgcv)
library(grf)
library(MatchIt)
library(marginaleffects)
library(arrow)
library(metafor)

current_path = dirname(rstudioapi::getSourceEditorContext()$path)
setwd(current_path)

source('GAM.R')
source('Covariates.R')

corn_df <- read_parquet(paste(current_path, '/../data/iGIS/d_igis12.parquet', sep = ''))

corn_df$treatment <- NaN
soybeans_ind <- corn_df$prioryr_crop == 'Soybeans'
corn_ind <- corn_df$prioryr_crop == 'Corn'
corn_df$treatment[soybeans_ind] <- 1
corn_df$treatment[corn_ind] <- 0
data_df_st<-corn_df[!is.na(corn_df$treatment),]
data_df_st$fyear = as.factor(data_df_st$year)

data_df_st <- as.data.frame(data_df_st)

n_all <- dim(data_df_st)[1]

normalize_col <- c(5:10, 15:64, 80:94)

re_mean <- apply(data_df_st[,normalize_col], MARGIN = 2, FUN = mean)
re_sd <- apply(data_df_st[,normalize_col], MARGIN = 2, FUN = sd)
mean_mat <- matrix(rep(re_mean, each = n_all), nrow = n_all)
sd_mat <- matrix(rep(re_sd, each = n_all), nrow = n_all)

data_df_st[, normalize_col] <- (data_df_st[, normalize_col] - mean_mat)/sd_mat
data_df_st <- as.data.frame(data_df_st)

data_df_st$tile_field_ID = paste(data_df_st[,1], data_df_st[,2], sep="")

#choose number of tile/field
set.seed(94703)
m <- 2e4
#randomly select tile
selected_tile <- sample(row.names(table(data_df_st$tile_field_ID)), m)
data_df_tmp <- data_df_st[data_df_st$tile_field_ID %in% selected_tile,]
data_df_tmp$ID <- 1:dim(data_df_tmp)[1]
#data_df_test <- data_df_st[!(data_df_st$field_ID %in% selected_tile), ] #for test set

data_df <- add.covariates(data_df_tmp)
# saveRDS(data_df, 'tmp_data_df.rds')
# data_df <- readRDS('tmp_data_df.rds')

##begin to fit the model year by year
system.time({
  k <- 50
  result <- GAM_function(data_df, method = 'GAM', k = k)
})
##saveRDS(result, './tmp_res.rds')
##result <- readRDS('./tmp_res.rds')
ate_by_year <- ate.GAM.object(result)
n_year <- length(unique(data_df$year))

##meta_analysis##
for (j in 1:n_year){
  
  year_tmp <- j + 2007
  
  data_df_fyear <- data_df %>% filter(year == year_tmp)
  
  data_df_fyear$ATE <- ate_by_year$ate_annual[[j]]
  
  if (j == 1){
    
    data_df_tmp <- data_df_fyear
  }else{
    data_df_tmp <- rbind(data_df_tmp, data_df_fyear)
  }
  
}


###end of this part, go to another file


##meta_analysis##
meta_df <- matrix(rep(0, 73*n_year), nrow = n_year)

for (j in 1:n_year){
  
  year_tmp <- j + 2007
  
  data_df_fyear <- data_df %>% filter(year == year_tmp)
  
  meta_df[j, 1:2] <- c(ate_by_year[1,j], ate_by_year[2,j]^2)
  
  meta_df[j, 3:73] <- apply(data_df_fyear[,normalize_col], FUN = mean, MARGIN = 2)
  
}

meta_df <- as.data.frame(meta_df)
colnames(meta_df) <- c('ate', 'ate.vi', colnames(data_df_fyear)[normalize_col])


##step 1: fit random-effects model
meta_res <- list()
covariats <- colnames(data_df_fyear)[normalize_col]
covariats <- covariats[7:length(covariats)]

for (j in 1:length(covariats)){
  
  mods <- as.formula(paste0(" ~ ", covariats[j]))
  
  meta_res[[j]] <- rma(ate, vi = ate.vi, 
                      data=meta_df, mods = mods,
                      test="knha")
  
}


report <- data.frame(covariats)
report$coef <- NaN
report$p_value <- NaN
report$sig <- NaN
report$R_square <- NaN

for (j in 1:length(covariats)){
  
  report$coef[j] <- meta_res[[j]]$beta[2,]
  report$p_value[j] <- meta_res[[j]]$pval[2]
  if (report$p_value[j] < 0.05){report$sig[j] <- 1}
  report$R_square[j] <- meta_res[[j]]$R2
  
}

##step 2: space model, great stuff
for (j in 1:n_year){
  
  year_tmp <- j + 2007
  
  data_df_fyear <- data_df %>% filter(year == year_tmp)
  
  ate_by_loc_year <- ate_cal(result[[j]], 
                             data_df_fyear,
                             pred = TRUE)
  
  data_df_fyear$treat_est <- ate_by_loc_year$pred
  
  if (j == 1){
    data_df_loc_year <- data_df_fyear
  }else{
    data_df_loc_year <- rbind(data_df_loc_year, data_df_fyear)
  }
  
}

  
for (j in 1:m){
  
  average_index <- c(4, 13:64, 80:94, 142)
  name_index <- c(1:2, 11:12, 65:67)
  ind_tmp <- data_df_loc_year$tile_field_ID == selected_tile[j]
  data_tmp = data_df_loc_year[ind_tmp, ]
  col_tmp_average <- apply(data_tmp[,average_index], 
                           MARGIN = 2, 
                           FUN = mean)
  data_tmp_tmp <- c(data_tmp[1,name_index],col_tmp_average)
  data_tmp_tmp <- as.data.frame(data_tmp_tmp)
  
  if (j == 1){
    aggregate_data <- data_tmp_tmp
  }else{
    aggregate_data <- rbind(aggregate_data, data_tmp_tmp)
  }
  print(j)
}

aggregate_data <- as.data.frame(aggregate_data)
saveRDS(aggregate_data, './tmp_aggregate_data.rds')
aggregate_data <- readRDS('tmp_aggregate_data.rds')

#report y~1 first
source('plots_new.R')
pp <- heterogeneity_plot(points_sf, maxp, minp, ps=0.5, TRUE)
ggsave('./plots/HTE.png', plot = pp, width = 11, height = 11, dpi = 300, bg = "white")

pp2 <- heterogeneity_plot(points_sf, 1500, -800, ps=0.5, TRUE)
ggsave('./plots/HTE2.png', plot = pp2, width = 11, height = 11, dpi = 300, bg = "white")

pp3 <- heterogeneity_plot(points_sf, 800, -400, ps=0.5, TRUE)
ggsave('./plots/HTE3.png', plot = pp3, width = 11, height = 11, dpi = 300, bg = "white")


#
meta_res_sp <- list()
covariats <- covariats[-51]

for (j in 1:length(covariats)){
  
  mods <- as.formula(paste0("treat_est ~ ", covariats[j]))
  
  meta_res_sp[[j]] <- lm(mods, data = aggregate_data)
  
}


report2 <- data.frame(covariats)
report2$coef <- NaN
report2$p_value <- NaN
report2$sig <- NaN
report2$R_square <- NaN

for (j in 1:length(covariats)){
  
  s <- summary(meta_res_sp[[j]])

  report2$coef[j] <- meta_res_sp[[j]]$coefficients[2]
  report2$p_value[j] <- s$coefficients[, "Pr(>|t|)"][2]
  if (report2$p_value[j] < 0.05){report2$sig[j] <- 1}
  report2$R_square[j] <- summary(meta_res_sp[[j]])$r.squared*100
  
}

####Part III: interaction between location and covariates
data_df_Tfac <- data_df_loc_year %>%
  group_by(fyear) %>%
  mutate(across(
    .cols = where(is.numeric) & !any_of(c("corn_yield", "treat_est")),   
    .fns = ~ mean(.x, na.rm = TRUE),
    .names = "{.col}"                              
  )) %>%
  ungroup()

meta_res_3 <- list()

for (j in 1:length(covariats)){
  
  mods <- as.formula(paste0("treat_est~",covariats[j],":fyear", 
                            sep = ''))
  
  meta_res_3[[j]] <- lm(mods, data = data_df_Tfac)
  
}


report3 <- data.frame(covariats)
report3$coef <- NaN
report3$p_value <- NaN
report3$sig <- NaN
report3$R_square <- NaN

for (j in 1:length(covariats)){
  
  s <- summary(meta_res_3[[j]])
  
  report3$coef[j] <- meta_res_3[[j]]$coefficients[2]
  report3$p_value[j] <- s$coefficients[, "Pr(>|t|)"][2]
  if (report3$p_value[j] < 0.05){report3$sig[j] <- 1}
  report3$R_square[j] <- summary(meta_res_3[[j]])$r.squared*100
  
}


####
data_df_Sfac <- data_df_loc_year %>%
  group_by(ftile_field_ID) %>%
  mutate(across(
    .cols = where(is.numeric) & !any_of(c("corn_yield", "treat_est")),   
    .fns = ~ mean(.x, na.rm = TRUE),
    .names = "{.col}"                              
  )) %>%
  ungroup()
data_df_Sfac$ftile_field_ID <- as.factor(data_df_Sfac$tile_field_ID)

meta_res_4 <- list()

for (j in 1:length(covariats)){
  
  mods <- as.formula(paste0("treat_est~",covariats[j],":ftile_field_ID", 
                            sep = ''))
  
  meta_res_4[[j]] <- lm(mods, data = data_df_Sfac)
  
}

report4 <- data.frame(covariats)
report4$coef <- NaN
report4$p_value <- NaN
report4$sig <- NaN
report4$report <- NaN

for (j in 1:length(covariats)){
  
  s <- summary(meta_res_4[[j]])
  
  report4$coef[j] <- meta_res_4[[j]]$coefficients[2]
  report4$p_value[j] <- s$coefficients[, "Pr(>|t|)"][2]
  if (report4$p_value[j] < 0.05){report4$sig[j] <- 1}
  report4$R_square[j] <- summary(meta_res_4[[j]])$r.squared*100
  
}





