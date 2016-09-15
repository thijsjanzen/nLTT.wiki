## Examples of MCMC and ABC-SMC fitting

The nLTT statistic is designed to replace the classic approach using a likelihood. In order to assess the performance of the nLTT statistic within an approximate Bayesian computation framework, we compare the performance with that a similar Bayesian approach using the likelihood: a Monte Carlo Markov Chain (MCMC) approach. The MCMC makes uses of Metropolis Hastings to propagate the chain.

## Using the classical likelihood approach: MCMC
We first need a tree to fit on. For simplicity we will only fit the birth rate of the birth-death model, but in principle this approach can be extended to any model that can generate a phylogenetic tree, provided that the likelihood is known (e.g. a time dependent speciation model, or diversity dependent speciation model). We use the package TESS to generate a tree following the birth-death model, keeping death (extinction) at zero:
```{r}
 set.seed(42)
 tree1 <- TESS::tess.sim.taxa(n = 1, nTaxa = 100, max = 100, lambda = 1.0, mu = 0.0)[[1]]
```

Before specifying our likelihood function, we have to specify our prior, which we'll set at an exponential function with a mean of 0.1.
```{r}
prior_dens <- function(val) {
   return( dexp( val[1], rate = 10) )
  }
```

We then specify our likelihood function, in order to perform the MCMC:
```{r}
    LL_B <- function(params, phy) {
    lnl <- TESS::tess.likelihood(ape::branching.times(phy),
                                 lambda = params[1], mu = 0.0,
                                 samplingProbability = 1, log = TRUE)
    prior1  <- log(prior_dens(params))
    return(lnl + prior1)
  }
```

We are now all set to perform the MCMC. Success of the MCMC depends on the length of the chain, and the size of the jumps (sigma). Furthermore the user has the option of restricting the MCMC to only make jumps in log-space, e.g. to perturbate the parameters after they have been log-transformed (after which they are exponentiated again). This ensures that the parameters do not go below zero. 
```{r}
  result <- mcmc_nltt( phy = tree1, likelihood_function = LL_B, parameters = c(1), logtransforms = c(TRUE),
                         iterations = 10000, burnin = 1000, thinning = 1, sigma = 1)
```


