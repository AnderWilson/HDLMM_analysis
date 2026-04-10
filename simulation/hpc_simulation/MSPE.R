options(echo=TRUE)

# Simulation number & seed
simnum <- as.numeric(Sys.getenv('SLURM_ARRAY_TASK_ID'))
print(simnum)
set.seed(seed=simnum*919)

## main code goes here
# 0. import package & Simulate data
Packages = c("ggplot2", "MASS", "dlmtree", "tidyverse", "caret")
lapply(Packages, library, character.only = TRUE)

# Scaling for MSPE training / testing
scale_exp <- function(exp_data){
    return((exp_data - mean(exp_data))/sd(exp_data))
}

Scn = 2

# Simulation
D <- sim.dlmtree(sim = LETTERS[Scn+3], n = 5000, error = 1)

# Create 10 folds
K = 10
folds = createFolds(y = D$dat$y, k = K, list = FALSE, returnTrain = FALSE)

mspe_add = c()
mspe_add_ex = c()
mspe_ns = c()
mspe_ns_ex = c()
mspe_all = c()
mspe_all_ex = c()
mspe_sub = c()
mspe_sub_ex = c()

for(fold in 1:K){
    train_idx <- (folds != fold)
    
    # training / testing
    if(Scn == 1){
      training_cov <- D$dat[train_idx,]
      training_exp <- list(
        e1 = scale_exp(D$exposure.dat$e1[train_idx,]), 
        e2 = scale_exp(D$exposure.dat$e2[train_idx,]),
        e3 = scale_exp(D$exposure.dat$e3[train_idx,])
      )
      
      testing_cov <- D$dat[!train_idx,]
      testing_exp <- list(
        e1 = scale_exp(D$exposure.dat$e1[!train_idx,]), 
        e2 = scale_exp(D$exposure.dat$e2[!train_idx,]), 
        e3 = scale_exp(D$exposure.dat$e3[!train_idx,]) 
      )
    } else {
      training_cov <- D$dat[train_idx,]
      training_exp <- list(
        e1 = scale_exp(D$exposure.dat$e1[train_idx,]), 
        e2 = scale_exp(D$exposure.dat$e2[train_idx,])
      )
      
      testing_cov <- D$dat[!train_idx,]
      testing_exp <- list(
        e1 = scale_exp(D$exposure.dat$e1[!train_idx,]), 
        e2 = scale_exp(D$exposure.dat$e2[!train_idx,])
      )
    }
    
    # HDLMMadd -----------------------------------------------------------------
    fit <- dlmtree(y ~ ., 
                   data = training_cov, 
                   exposure.data = training_exp, 
                   mixture.interactions = "none", 
                   shrinkage = "all", # all , exposures, trees
                   dlm.type = "hdlmm", 
                   n.burn = 2500, n.iter = 10000, n.thin = 10, n.trees = 20, 
                   diagnostics = F)
    
    pred_y <- predict.dlmtree(fit, testing_cov, testing_exp)
    
    # Expected
    rmse_add_ex <- mean((testing_cov$y - pred_y$ztg - pred_y$fhat)^2)
    mspe_add_ex <- c(mspe_add_ex, rmse_add_ex)
    
    # Predicted
    rmse_add <- mean((testing_cov$y - pred_y$y)^2)
    mspe_add <- c(mspe_add, rmse_add)
    
    # HDLMMns -----------------------------------------------------------------
    fit <- dlmtree(y ~ ., 
                   data = training_cov, 
                   exposure.data = training_exp, 
                   mixture.interactions = "noself", 
                   shrinkage = "all",       # all , exposures, trees
                   dlm.type = "hdlmm", 
                   n.burn = 2500, n.iter = 10000, n.thin = 10, n.trees = 20, 
                   diagnostics = F)
    
    pred_y <- predict.dlmtree(fit, testing_cov, testing_exp)
    
    # Expected
    rmse_ns_ex <- mean((testing_cov$y - pred_y$ztg - pred_y$fhat)^2)
    mspe_ns_ex <- c(mspe_ns_ex, rmse_ns_ex)
    
    # Predicted
    rmse_ns <- mean((testing_cov$y - pred_y$y)^2)
    mspe_ns <- c(mspe_ns, rmse_ns)
    
    # TDLMMall -----------------------------------------------------------------
    fit <- tdlmm(y ~ ., 
                 data = training_cov, 
                 exposure.data = training_exp, 
                 mixture.interactions = "noself",
                 family = "gaussian",
                 n.burn = 2500, n.iter = 10000, n.thin = 10, n.trees = 20)
    
    fit_sum <- summary(fit, keep.mcmc = T)
    
    # List of MCMC samples
    iter = seq(fit$mcmcIter)

    if(Scn == 1){
      main_draws = list(e1 = t(fit_sum$DLM$e1$mcmc), 
                        e2 = t(fit_sum$DLM$e2$mcmc), 
                        e3 = t(fit_sum$DLM$e3$mcmc))
      
      mix_draws = list("e1-e2" = fit_sum$MIX$`e1-e2`$mcmc,
                       "e1-e3" = fit_sum$MIX$`e1-e3`$mcmc,
                       "e2-e3" = fit_sum$MIX$`e2-e3`$mcmc)
    } else {
      main_draws = list(e1 = t(fit_sum$DLM$e1$mcmc), 
                        e2 = t(fit_sum$DLM$e2$mcmc))
      
      mix_draws = list("e1-e2" = fit_sum$MIX$`e1-e2`$mcmc)
    }
    
    # G-computation results
    pred = matrix(NA, nrow = nrow(testing_cov), ncol = length(iter))
    
    # Sample size
    n = nrow(testing_cov)
    
    # fixed effect
    ztg.draws <- as.matrix(testing_cov) %*% t(fit$gamma)
    
    # Main effect
    fhat.draws <- matrix(0, nrow = n, ncol = fit$mcmcIter)
    for(exp in fit$expNames){
      fhat.draws <- fhat.draws + testing_exp[[exp]] %*% t(main_draws[[exp]])
    }
    
    # Interaction effect
    for(mix in names(mix_draws)){
      e1 <- unlist(strsplit(mix, "-"))[[1]] # First exposure name
      e2 <- unlist(strsplit(mix, "-"))[[2]] # Second exposure name
      
      tmp <- matrix(0, nrow = n, ncol = fit$mcmcIter)
      for(i in 1:n){
        for(j in 1:fit$mcmcIter){
          tmp[i, j] <- t(testing_exp[[e2]][i, ]) %*% mix_draws[[mix]][,,j] %*% testing_exp[[e1]][i, ]
        }
      }
    }
    
    fhat.draws <- fhat.draws + tmp
    
    # Expectation mcmc
    pred_y <- rowMeans(ztg.draws + fhat.draws + sapply(1:fit$mcmcIter, function(i) rnorm(nrow(ztg.draws), 0, sqrt(fit$sigma2[i]))))
    
    # Expected
    rmse_all_ex <- mean((testing_cov$y - rowMeans(ztg.draws) - rowMeans(fhat.draws))^2)
    mspe_all_ex <- c(mspe_all_ex, rmse_all_ex)
    
    # Predicted
    rmse_all <- mean((testing_cov$y - pred_y)^2)
    mspe_all <- c(mspe_all, rmse_all)
}
    
# Return
output_df <- data.frame(SimNum = simnum,
                        Scenario = Scn,
                        HDLMMadd = mean(mspe_add),
                        HDLMMadd_ex = mean(mspe_add_ex),
                        HDLMMns = mean(mspe_ns),
                        HDLMMns_ex = mean(mspe_ns_ex),
                        TDLMMall = mean(mspe_all),
                        TDLMMall_ex = mean(mspe_all_ex))
                            
write.table(output_df, file = paste0("/projects/seongwon@colostate.edu/HDLM/Output/MSPE/Sim/mspe_",simnum,".txt"), row.names=FALSE, col.names=FALSE, sep=",")

warnings()