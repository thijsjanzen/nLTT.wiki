## What is the nLTT statistic?

The nLTT statistic is a likelihood free summary statistic to compare the similarity between two phylogenetic trees. It calculates the distance between the lineage through time curves of the two trees, after normalizing the lineage through time curves with respect to the maximum number of lineages obtained in each tree, and with respect to the total time between the root and the tips of the tree.

A picture says more than a thousand words, so let's show some worked examples.

# Worked Examples

## nLTT statistic & nLTT plot
In order to provide some worked examples, we first generate two random phylogenetic trees, with similar parameter settings. Using the [TESS package](https://cran.r-project.org/web/packages/TESS/index.html) we simulate one tree with lambda = 0.4, and one tree with lambda = 0.25, both for 10 million years.

```{r}
    set.seed(42)
    tree1 <- TESS::tess.sim.age(n=1,age=10,lambda=0.4,mu=0)[[1]]
    tree2 <- TESS::tess.sim.age(n=1,age=10,lambda=0.25,mu=0)[[1]]
    par(mfrow=c(1,2)); par(mar=c(2,2,2,2))
    plot(tree1); plot(tree2)
```
The two trees look similar, but are not identical in shape:
![Phylo tree plots](http://i.imgur.com/xalAqrR.png)

This becomes even more obvious when we plot their normalized Lineage Through Time plots:
```{r}
    nltt_plot(tree1,col="red")
    nltt_lines(tree2,col="blue")
    legend("topleft",c("tree1","tree2"),col=c("red","blue"),lty=1)
```

![nLTT tree plots](http://i.imgur.com/vuk97la.png)

Furthermore, we can now calculate the difference between the two nLTT lines using nLTTstat, and it's more precise counterpart nLTTstat_exact:
```{r}
nLTTstat(tree1,tree2)
> 0.07696229
nLTTstat_exact(tree1,tree2)
> 0.07697467
```

Which yields almost identical results. The function nLTTstat constructs two approximate step functions, from which it calculates the difference and integrates this difference from 0 to 1. The function nLTTstat_exact iterates through all the (normalized) branching times and for each time point calculates the difference and multiplies it with the time since the previous timepoint (e.g. manual integration). Typically results for nLTTstat and nLTTstat_exact are highly similar. For smaller trees nLTTstat_exact is preferred, as it has higher accuracy, and is faster. For extremely large trees (+500 tips) nLTTstat is faster, and the sacrifice in accuracy is minimal.

## Average nLTT matrix & Average nLTT plot
