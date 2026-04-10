options(echo=TRUE)

# Simulation number & seed
simnum <- as.numeric(Sys.getenv('SLURM_ARRAY_TASK_ID'))
print(simnum)
set.seed(seed=simnum*919)

## main code goes here
# 0. import package & Simulate data
Packages = c("ggplot2", "MASS", "dlmtree", "tidyverse")
lapply(Packages, library, character.only = TRUE)

Scn = 1

# Simulation
D <- sim.dlmtree(sim = LETTERS[Scn+3], n = 5000, error = 1)
fit <- tdlmm(y ~ ., 
             data = D$dat, 
             exposure.data = D$exposure.dat, 
             mixture.interactions = "noself",
             family = "gaussian",
             n.trees = 10, n.burn = 2500, n.iter = 10000, n.thin = 20,
             mix.prior = ifelse(Scn == 1, 0.783, 0.638))

# Number of trees assigned for each exposure
print(colMeans(fit$expCount))

# Summary
fit_sum <- summary(fit, conf.level = 0.95)

# Scenario 1
if(Scn == 1){
    # ---------------------
    # RMSE & Coverage
    # ---------------------
    # Compute true DLM
    n = nrow(D$dat)
    exposure = 1:length(D$exposure.dat)
    true_dlm_list = list(e1 = matrix(0, nrow = n, ncol = ncol(D$exposure.dat$e1)),
                         e2 = matrix(0, nrow = n, ncol = ncol(D$exposure.dat$e2)),
                         e3 = matrix(0, nrow = n, ncol = ncol(D$exposure.dat$e3)))
    
    for(exp in exposure){
      exp_idx = D$fixedIdx[[exp]]
      for(idx in exp_idx){
        true_dlm_list[[exp]][idx, ] = D$dlmFun(D$dat[idx, , drop = F])/D$sd.f
      }
    }
    
    # Compute RMSE
    rmse = rep(NA, length(exposure))
    for(exp in exposure){
      error_mtx <- sweep(true_dlm_list[[exp]], 2, fit_sum$DLM[[exp]]$marg.matfit)
      row_rmse <- sqrt(rowMeans(error_mtx^2))
      rmse[exp] <- mean(row_rmse)
    }

    # Compute CrI & Coverage
    coverage = rep(NA, length(exposure))
    for(exp in exposure){
      covered_mtx <- (fit_sum$DLM[[exp]]$marg.cilower < true_dlm_list[[exp]]) & (true_dlm_list[[exp]] < fit_sum$DLM[[exp]]$marg.ciupper)
      row_ci <- rowMeans(covered_mtx)
      coverage[exp] <- mean(row_ci)
    }
    
    # TP / FP / Precision
    row_tp = rep(NA, n)
    row_fp = rep(NA, n)
    
    for(row in 1:n){
      # e1
      cw_e1 <- sum(true_dlm_list[[1]][row, ] > 0)   # Critical window
      ncw_e1 <- sum(true_dlm_list[[1]][row, ] == 0) # Non-critical window
      cc_e1 <- sum((fit_sum$DLM[[1]]$marg.cilower > 0) & (true_dlm_list[[1]][row, ] > 0)) # correctly classified
      fc_e1 <- sum(((fit_sum$DLM[[1]]$marg.cilower > 0) | (fit_sum$DLM[[1]]$marg.ciupper < 0)) & (true_dlm_list[[1]][row, ] == 0))
      
      # e2
      cw_e2 <- sum(true_dlm_list[[2]][row, ] > 0)   # Critical window
      ncw_e2 <- sum(true_dlm_list[[2]][row, ] == 0) # Non-critical window
      cc_e2 <- sum((fit_sum$DLM[[2]]$marg.cilower > 0) & (true_dlm_list[[2]][row, ] > 0)) # correctly classified
      fc_e2 <- sum(((fit_sum$DLM[[2]]$marg.cilower > 0) | (fit_sum$DLM[[2]]$marg.ciupper < 0)) & (true_dlm_list[[2]][row, ] == 0))
      
      # e3
      cw_e3 <- sum(true_dlm_list[[3]][row, ] > 0)   # Critical window
      ncw_e3 <- sum(true_dlm_list[[3]][row, ] == 0) # Non-critical window
      cc_e3 <- sum((fit_sum$DLM[[3]]$marg.cilower > 0) & (true_dlm_list[[3]][row, ] > 0)) # correctly classified
      fc_e3 <- sum(((fit_sum$DLM[[3]]$marg.cilower > 0) | (fit_sum$DLM[[3]]$marg.ciupper < 0)) & (true_dlm_list[[3]][row, ] == 0))
      
      # tp / fp
      row_tp[row] <- (cc_e1 + cc_e2 + cc_e3) / (cw_e1 + cw_e2 + cw_e3)
      row_fp[row] <- (fc_e1 + fc_e2 + fc_e3) / (ncw_e1 + ncw_e2 + ncw_e3)
    }
    
    (tp = mean(row_tp))
    (fp = mean(row_fp))
    (precision = tp / (tp + fp))
    
    # Output data frame
    output_df <- data.frame(SimNum = simnum,
                            Scenario = Scn,
                            Method = "TDLMMall",
                            RMSE_e1 = rmse[1],
                            RMSE_e2 = rmse[2],
                            RMSE_e3 = rmse[3],
                            Coverage_e1 = coverage[1],
                            Coverage_e2 = coverage[2],
                            Coverage_e3 = coverage[3],
                            TP = tp,
                            FP = fp,
                            Prec = precision)
} else { # Scenario 2

    # RMSE & Coverage
    mod = D$dat %>% select(-y)
    n = nrow(D$dat)
    exposure = 1:length(D$exposure.dat)
    true_dlm_list = list(e1 = matrix(0, nrow = n, ncol = ncol(D$exposure.dat$e1)),
                         e2 = matrix(0, nrow = n, ncol = ncol(D$exposure.dat$e2)))
    
    for(exp in exposure){
      if(exp == 1){
        for(g in 1:2){ # Two groups of main effect from e1 (margDLM1)
          g_idx = D$fixedIdx[[g]]
          if(g == 1){
            for(idx in g_idx){ # Need to add marginalization from e2 but the mean is 0 
              true_dlm_list[[exp]][idx, ] = (D$dat$mod_scale[idx]) * D$dlmFun(D$dat[idx, , drop = F])$e1 / D$sd.f
            }
          } else {
            for(idx in g_idx){
              true_dlm_list[[exp]][idx, ] = (D$dat$mod_scale[idx]) * D$dlmFun(D$dat[idx, , drop = F]) / D$sd.f
            }
          }
        }
      # } else {
      #   true_dlm_list[[exp]] = 0 # No main effect from e2 (margDLM2)
      # }
      }
    }
    
    # Compute RMSE
    rmse = rep(NA, length(exposure))
    for(exp in exposure){
      error_mtx <- sweep(true_dlm_list[[exp]], 2, fit_sum$DLM[[exp]]$marg.matfit)
      row_rmse <- sqrt(rowMeans(error_mtx^2))
      rmse[exp] <- mean(row_rmse)
    }
    rmse*100
    
    # Compute CrI & Coverage
    coverage = rep(NA, length(exposure))
    for(exp in exposure){
      covered_mtx <- (fit_sum$DLM[[exp]]$marg.cilower < true_dlm_list[[exp]]) & (true_dlm_list[[exp]] < fit_sum$DLM[[exp]]$marg.ciupper)
      row_ci <- rowMeans(covered_mtx)
      coverage[exp] <- mean(row_ci)
    }
    coverage
    
    
    # TP / FP / Precision -> Need to combine the exposures as fp may have 0 denominator
    row_tp = rep(NA, n)
    row_fp = rep(NA, n)
    
    for(row in 1:n){
      # e1
      cw_e1 <- sum(true_dlm_list[[1]][row, ] > 0)   # Critical window
      ncw_e1 <- sum(true_dlm_list[[1]][row, ] == 0) # Non-critical window
      cc_e1 <- sum((fit_sum$DLM[[1]]$marg.cilower > 0) & (true_dlm_list[[1]][row, ] > 0)) # correctly classified
      fc_e1 <- sum(((fit_sum$DLM[[1]]$marg.cilower > 0) | (fit_sum$DLM[[1]]$marg.ciupper < 0)) & (true_dlm_list[[1]][row, ] == 0))
      
      # e2
      cw_e2 <- sum(true_dlm_list[[2]][row, ] > 0)   # Critical window
      ncw_e2 <- sum(true_dlm_list[[2]][row, ] == 0) # Non-critical window
      cc_e2 <- sum((fit_sum$DLM[[2]]$marg.cilower > 0) & (true_dlm_list[[2]][row, ] > 0)) # correctly classified
      fc_e2 <- sum(((fit_sum$DLM[[2]]$marg.cilower > 0) | (fit_sum$DLM[[2]]$marg.ciupper < 0)) & (true_dlm_list[[2]][row, ] == 0))
      
      # tp / fp
      row_tp[row] <- (cc_e1 + cc_e2) / (cw_e1 + cw_e2)
      row_fp[row] <- (fc_e1 + fc_e2) / (ncw_e1 + ncw_e2)
    }
    
    (tp = mean(row_tp))
    (fp = mean(row_fp))
    (precision = tp / (tp + fp))
    
    
    # Output data frame
    output_df <- data.frame(SimNum = simnum,
                            Scenario = Scn,
                            Method = "TDLMMall",
                            RMSE_e1 = rmse[1],
                            RMSE_e2 = rmse[2],
                            Coverage_e1 = coverage[1],
                            Coverage_e2 = coverage[2],
                            TP = tp,
                            FP = fp,
                            Prec = precision)
}

# Performance measure
write.table(output_df, file = paste0("/projects/seongwon@colostate.edu/HDLM/Output/all/Measure/all_",simnum,".txt"), row.names=FALSE, col.names=FALSE, sep=",")

