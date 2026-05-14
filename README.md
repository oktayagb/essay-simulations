# essay-simulations

R scripts I used for the simulations in my Part III essay on Boulevard (a regularized boosting method with a known limiting distribution).

I didn't write the Boulevard implementation from scratch. The base code is from [siriuz42/boulevard](https://github.com/siriuz42/boulevard), which accompanies the paper *Boulevard: Regularized Stochastic Gradient Boosted Trees and Their Limiting Distribution* (arXiv:[1806.09762](https://arxiv.org/abs/1806.09762)). I cloned that repo and built on top of it.

What's mine: `debug_tree.R`, `exp5_stress_test.R`, `run_all_experiments.R`, and `generate_tables.R`. I also tweaked `honestRpart.R` in a few places. Everything else (`limiting.R`, `lambda.R`, `kernelRidge.R`, `performance.R`, `performance4.R`) is untouched from siriuz42's repo.

`honestRpart.R` is the main library — it depends on `rpart`, `treeClust`, and `plotrix`.

Heads up: `generate_tables.R` has a hardcoded `setwd("/Users/oktayagbulut/SLIP")` you'll need to change before running it.
