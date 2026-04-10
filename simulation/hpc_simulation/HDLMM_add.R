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
fit <- dlmtree(y ~ ., 
               data = D$dat, 
               exposure.data = D$exposure.dat, 
               mixture.interactions = "none", 
               shrinkage = "all", # all , exposures, trees
               dlm.type = "hdlmm", 
               n.burn = 2500, n.iter = 10000, n.thin = 10, n.trees = 20,
               mixture.prior = ifelse(Scn == 1, 0.783, 0.638),
               diagnostics = F)


# Number of trees assigned for each exposure
print(fit$expCount[1,])

# DLM & MIX process
DLM <- fit$TreeStructs %>% mutate(exp = exp + 1)

# Scenario 1
if(Scn == 1){
    # ---------------------
    # RMSE & Coverage
    # ---------------------
    mod = D$dat %>% select(-y)
    n = nrow(mod) 
    exposure = 1:length(D$exposure.dat)
    
    # Build 'draws' list for each exposure
    draws <- lapply(1:fit$mcmcIter, function(i) matrix(0.0, n, fit$pExp))
    draws_list <- list(e1 = draws,
                       e2 = draws,
                       e3 = draws)
    
    # Iterate through DLM matrix and add to draws
    print(paste0("Total number of DLM rows are ", nrow(DLM)))
    
    for(exp in exposure){
      for(i in 1:nrow(DLM)){
        
        # Check if it is the selected exposure
        if(DLM$exp[i] != exp){
          next
        }
        
        # Extract mcmc iteration count and the rule
        Iter <- DLM$Iter[i]
        Rule <- DLM$Rule[i]
        if (Rule == ""){
          idx <- 1:n
        } else {
          idx <- which(eval(parse(text = Rule)))
        }
        
        t <- DLM$tmin[i]:DLM$tmax[i]
        est <- DLM$est[i]
        draws_list[[exp]][[Iter]][idx, t] <- draws_list[[exp]][[Iter]][idx, t] + est
      }
    }
      
    # posterior mcmc calculation
    dlmest_list <- list(e1 = list(dlmest = NA, 
                                  dlmest.lower = NA, 
                                  dlmest.upper = NA),
                        e2 = list(dlmest = NA, 
                                  dlmest.lower = NA, 
                                  dlmest.upper = NA),
                        e3 = list(dlmest = NA, 
                                  dlmest.lower = NA, 
                                  dlmest.upper = NA))
    
    for(exp in exposure){
      draws <- array(do.call(c, draws_list[[exp]]), c(n, fit$pExp, fit$mcmcIter))
      
      # Exposure effect plot
      dlmest_list[[exp]][[1]] <- sapply(1:(fit$pExp), function(t) {rowMeans(draws[, t, , drop=F])}) # All of n / t = 1 / all mcmc // Mean
      dlmest_list[[exp]][[2]] <- sapply(1:(fit$pExp), function(t) {apply(draws[, t, , drop=F], 1, quantile, probs = (1 - 0.95)/2)})  # Lower
      dlmest_list[[exp]][[3]] <- sapply(1:(fit$pExp), function(t) {apply(draws[, t, , drop=F], 1, quantile, probs = 1 - (1 - 0.95)/2)}) # Upper
    }
    
    
    # Compute true DLM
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
      error_mtx <- true_dlm_list[[exp]] - dlmest_list[[exp]][[1]]
      row_rmse <- sqrt(rowMeans(error_mtx^2))
      rmse[exp] <- mean(row_rmse)
    }
    rmse
    
    
    # Compute CrI & Coverage
    coverage = rep(NA, length(exposure))
    for(exp in exposure){
      covered_mtx <- (dlmest_list[[exp]][[2]] < true_dlm_list[[exp]]) & (true_dlm_list[[exp]] < dlmest_list[[exp]][[3]])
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
      cc_e1 <- sum((dlmest_list[[1]][[2]][row, ] > 0) & (true_dlm_list[[1]][row, ] > 0)) # correctly classified
      fc_e1 <- sum(((dlmest_list[[1]][[2]][row, ] > 0) | (dlmest_list[[1]][[3]][row, ] < 0)) & (true_dlm_list[[1]][row, ] == 0))
      
      # e2
      cw_e2 <- sum(true_dlm_list[[2]][row, ] > 0)   # Critical window
      ncw_e2 <- sum(true_dlm_list[[2]][row, ] == 0) # Non-critical window
      cc_e2 <- sum((dlmest_list[[2]][[2]][row, ] > 0) & (true_dlm_list[[2]][row, ] > 0)) # correctly classified
      fc_e2 <- sum(((dlmest_list[[2]][[2]][row, ] > 0) | (dlmest_list[[2]][[3]][row, ] < 0)) & (true_dlm_list[[2]][row, ] == 0))
      
      # e3
      cw_e3 <- sum(true_dlm_list[[3]][row, ] > 0)   # Critical window
      ncw_e3 <- sum(true_dlm_list[[3]][row, ] == 0) # Non-critical window
      cc_e3 <- sum((dlmest_list[[3]][[2]][row, ] > 0) & (true_dlm_list[[3]][row, ] > 0)) # correctly classified
      fc_e3 <- sum(((dlmest_list[[3]][[2]][row, ] > 0) | (dlmest_list[[3]][[3]][row, ] < 0)) & (true_dlm_list[[3]][row, ] == 0))
      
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
                            Method = "HDLMMadd",
                            RMSE_e1 = rmse[1],
                            RMSE_e2 = rmse[2],
                            RMSE_e3 = rmse[3],
                            Coverage_e1 = coverage[1],
                            Coverage_e2 = coverage[2],
                            Coverage_e3 = coverage[3],
                            treenum_e1 = colMeans(fit$expCount>0)[1],
                            treenum_e2 = colMeans(fit$expCount>0)[2],
                            treenum_e3 = colMeans(fit$expCount>0)[3],
                            TP = tp,
                            FP = fp,
                            Prec = precision)
} else { # Scenario 2

    # RMSE & Coverage
    mod = D$dat %>% select(-y)
    n = nrow(mod) 
    exposure = 1:length(D$exposure.dat)
    
    # Build 'draws' list for each exposure
    draws <- lapply(1:fit$mcmcIter, function(i) matrix(0.0, n, fit$pExp))
    draws_list <- list(e1 = draws, e2 = draws)
    
    # Iterate through DLM matrix and add to draws
    print(paste0("Total number of DLM rows are ", nrow(DLM)))
    
    for(exp in exposure){
      for(i in 1:nrow(DLM)){
        
        # Check if it is the selected exposure
        if(DLM$exp[i] != exp){
          next
        }
        
        # Extract mcmc iteration count and the rule
        Iter <- DLM$Iter[i]
        Rule <- DLM$Rule[i]
        if (Rule == ""){
          idx <- 1:n
        } else {
          idx <- which(eval(parse(text = Rule)))
        }
        
        t <- DLM$tmin[i]:DLM$tmax[i]
        est <- DLM$est[i]
        draws_list[[exp]][[Iter]][idx, t] <- draws_list[[exp]][[Iter]][idx, t] + est
      }
    }
    
    # posterior mcmc calculation
    dlmest_list <- list(e1 = list(dlmest = NA, 
                                  dlmest.lower = NA, 
                                  dlmest.upper = NA),
                        e2 = list(dlmest = NA, 
                                  dlmest.lower = NA, 
                                  dlmest.upper = NA))
    
    for(exp in exposure){
      draws <- array(do.call(c, draws_list[[exp]]), c(n, fit$pExp, fit$mcmcIter))
      
      # Exposure effect plot
      dlmest_list[[exp]][[1]] <- sapply(1:(fit$pExp), function(t) {rowMeans(draws[, t, , drop=F])}) # All of n / t = 1 / all mcmc // Mean
      dlmest_list[[exp]][[2]] <- sapply(1:(fit$pExp), function(t) {apply(draws[, t, , drop=F], 1, quantile, probs = (1 - 0.95)/2)})  # Lower
      dlmest_list[[exp]][[3]] <- sapply(1:(fit$pExp), function(t) {apply(draws[, t, , drop=F], 1, quantile, probs = 1 - (1 - 0.95)/2)}) # Upper
    }
    
    
    # Compute true DLM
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
      } else {
        true_dlm_list[[exp]][idx, ] = 0 # No main effect from e2 (margDLM2)
      }
    }
    
    # Compute RMSE
    rmse = rep(NA, length(exposure))
    for(exp in exposure){
      error_mtx <- true_dlm_list[[exp]] - dlmest_list[[exp]][[1]]
      row_rmse <- sqrt(rowMeans(error_mtx^2))
      rmse[exp] <- mean(row_rmse)
    }
    rmse
    
    # Compute CrI
    coverage = rep(NA, length(exposure))
    for(exp in exposure){
      covered_mtx <- (dlmest_list[[exp]][[2]] < true_dlm_list[[exp]]) & (true_dlm_list[[exp]] < dlmest_list[[exp]][[3]])
      row_ci <- rowMeans(covered_mtx)
      coverage[exp] <- mean(row_ci)
    }
    
    
    # TP / FP / Precision -> Need to combine the exposures as fp may have 0 denominator
    row_tp = rep(NA, n)
    row_fp = rep(NA, n)

    for(row in 1:n){
      # e1
      cw_e1 <- sum(true_dlm_list[[1]][row, ] > 0)   # Critical window
      ncw_e1 <- sum(true_dlm_list[[1]][row, ] == 0) # Non-critical window
      cc_e1 <- sum((dlmest_list[[1]][[2]][row, ] > 0) & (true_dlm_list[[1]][row, ] > 0)) # correctly classified
      fc_e1 <- sum(((dlmest_list[[1]][[2]][row, ] > 0) | (dlmest_list[[1]][[3]][row, ] < 0)) & (true_dlm_list[[1]][row, ] == 0))
      
      # e2
      cw_e2 <- sum(true_dlm_list[[2]][row, ] > 0)   # Critical window
      ncw_e2 <- sum(true_dlm_list[[2]][row, ] == 0) # Non-critical window
      cc_e2 <- sum((dlmest_list[[2]][[2]][row, ] > 0) & (true_dlm_list[[2]][row, ] > 0)) # correctly classified
      fc_e2 <- sum(((dlmest_list[[2]][[2]][row, ] > 0) | (dlmest_list[[2]][[3]][row, ] < 0)) & (true_dlm_list[[2]][row, ] == 0))
      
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
                            Method = "HDLMMadd",
                            RMSE_e1 = rmse[1],
                            RMSE_e2 = rmse[2],
                            Coverage_e1 = coverage[1],
                            Coverage_e2 = coverage[2],
                            treenum_e1 = colMeans(fit$expCount>0)[1],
                            treenum_e2 = colMeans(fit$expCount>0)[2],
                            TP = tp,
                            FP = fp,
                            Prec = precision)
}


# Performance measure
write.table(output_df, file = paste0("/projects/seongwon@colostate.edu/HDLM/Output/add/Measure/add_",simnum,".txt"), row.names=FALSE, col.names=FALSE, sep=",")

# PIP
write.table(t(pip(fit)), file = paste0("/projects/seongwon@colostate.edu/HDLM/Output/add/PIP/add_pip_",simnum,".txt"), row.names=FALSE, col.names=FALSE, sep=",")
