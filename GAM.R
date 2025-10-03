GAM_function <- function(data_df, method = 'GAM', k = k){
  
  #####PCA component
  spatial <- '+ s(lon, lat, k = k) +'

  treatment <- paste(c('s(lon, lat, k = k, by = treatment)',
                       's(lon, lat, k = k, by = PC.1xTRT)',
                       's(lon, lat, k = k, by = PC.2xTRT)',
                       's(lon, lat, k = k, by = PC.3xTRT) +'),
                      collapse = " + ")
#by=c('trt', co')
  covariate <- paste(c('s(lon, lat, k = k, by = PC.W1)',
                       's(lon, lat, k = k, by = PC.W2)',
                       's(lon, lat, k = k, by = PC.D1)',
                       's(lon, lat, k = k, by = PC.D2)',
                       's(lon, lat, k = k, by = PC.U1)',
                       's(lon, lat, k = k, by = PC.U2)',
                       's(lon, lat, k = k, by = PC.S1)',
                       's(lon, lat, k = k, by = nccpi3corn_mean)',
                       's(lon, lat, k = k, by = PC.1xPC.2)',
                       's(lon, lat, k = k, by = PC.2xPC.3)',
                       's(lon, lat, k = k, by = PC.1xNCCPI)',
                       's(lon, lat, k = k, by = PC.2xNCCPI)',
                       's(lon, lat, k = k, by = PC.3xNCCPI)'),
                       collapse = " + ")
  
  
  formula <- as.formula(paste0("corn_yield ~ ", treatment, spatial, covariate))
  
  n_year <- length(unique(data_df$year))
  fit <- list()
  
  for (j in 1:n_year){
    
    year_tmp <- j + 2007
    
    data_df_fyear <- data_df %>% filter(year == year_tmp)
    
    fit[[j]] <- gam(formula = formula, data = data_df_fyear)
      
    print(j)
  }
  
  return(fit)
}

ate.GAM.object <- function(res, method){
  
  n_year <- length(unique(data_df$year))
  
  ate_report <- list()
  ate_report$ate_annual <- list()
  
  ate_sptial <- rep(0, n_year)
  ate_sptial.se <- rep(0, n_year)
  
  for (j in 1:n_year){
    
    year_tmp <- j + 2007
    
    data_df_fyear <- data_df %>% filter(year == year_tmp)
    
    ate_spatial_tmp <- ate_cal(res[[j]], data_df_fyear, 'spatial')
    
    ate_sptial[j] <- ate_spatial_tmp$fit
    ate_sptial.se[j] <- ate_spatial_tmp$se.fit
    
    ate_report$ate_annual[[j]] <- ate_spatial_tmp$pred
    
    print(j)
  }
  
  ate_report$ate <- rbind(ate_sptial,
                     ate_sptial.se)
  
  
  
  return(ate_report)
}


##other function for GAM object
ate_cal <- function(res_tmp, data_df_new, method = 'non-spatial', pred = FALSE){
  
  ate_report <- list()
  
  data_df_new$treatment <- 1
  data_df_new$PC.1xTRT <- data_df_new$PC.W1 * data_df_new$treatment
  data_df_new$PC.2xTRT <- data_df_new$PC.U1 * data_df_new$treatment
  data_df_new$PC.3xTRT <- data_df_new$PC.D1 * data_df_new$treatment
  
  predict.tmp <- predict(res_tmp, 
                         newdata = data_df_new, 
                         type = "terms", 
                         terms = "s(lon,lat):treatment",
                         se.fit = TRUE)
  
  predict.pc.1 <- predict(res_tmp, 
                         newdata = data_df_new, 
                         type = "terms", 
                         terms = "s(lon,lat):PC.1xTRT",
                         se.fit = TRUE)
  
  predict.pc.2 <- predict(res_tmp, 
                         newdata = data_df_new, 
                         type = "terms", 
                         terms = "s(lon,lat):PC.2xTRT",
                         se.fit = TRUE)
  
  predict.pc.3 <- predict(res_tmp, 
                         newdata = data_df_new, 
                         type = "terms", 
                         terms = "s(lon,lat):PC.3xTRT",
                         se.fit = TRUE)
  
  
  ate_report$pred <-  predict.tmp$fit + 
                           predict.pc.1$fit + 
                           predict.pc.2$fit + 
                           predict.pc.3$fit
  
  if (pred == FALSE){
    ate_report$fit <- mean(ate_report$pred)
    ate_report$se.fit <- ate_se_spatial(res_tmp, data_df_new)
  }
  

  return(ate_report)
}

ate_se_spatial <- function(res_tmp, data_df_new){
  
  # predict.tmp <- predict(res_tmp, 
  #                        newdata = data_df_new, 
  #                        type="lpmatrix", 
  #                        terms = "s(lon,lat):treatment")
  
  predict.pp <- predict(res_tmp, 
                         newdata = data_df_new, 
                         type="lpmatrix")
  
  ll <- 4 * k
  
  X.lp <- predict.pp[,2:(ll+1)]
  X <- apply(X.lp, MARGIN = 2, FUN = mean)
  Vp <- res_tmp$Vp[2:(ll+1), 2:(ll+1)]
  
  tr.Vp <- t(X) %*% Vp %*% X
  sqrt(as.numeric(tr.Vp))
  
  # sp.index <- predict.tmp[1,] != 0
  # n <- dim(data_df_new)[1]
  # X.lp <- predict.tmp[, sp.index]
  # X <- apply(X.lp, MARGIN = 2, FUN = mean)
  # Vp <- res_tmp$Vp[sp.index, sp.index]
  # tr.Vp <- t(X) %*% Vp %*% X
  
  return(sqrt(as.numeric(tr.Vp)))
}









