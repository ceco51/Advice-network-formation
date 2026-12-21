# Agent-Based Modeling of Advice Network Formation

This repository contains an agent-based model of organizational advice network formation, informed by Lazega's empirical network data on a corporate law firm. The model investigates how status, expertise, and homophily shape advice-seeking decisions, and how the resulting network structure feeds back into the evolution of individual status and expertise.

## Model

Agents form and dissolve directed advice-seeking ties according to a logistic decision rule accounting for differences in status and expertise, as well as homophily in age, gender, and office. Status and expertise evolve endogenously as a function of agents' incoming and outgoing ties.

## Contents

- **[abm_sweeps.R](abm_sweeps.R)**
  R implementation of the agent-based model and a large-scale parallel parameter exploration pipeline using `igraph`, `foreach`, and `doParallel`.

  The experimental design comprises:
  - 6,250 parameter combinations;
  - 20 stochastic replications per combination;
  - 125,000 simulations in total, with 1,000 iterations each.

  The reported runs used 40 parallel workers; the number of workers is configurable. Simulation outputs include network density, transitivity, modularity, in- and out-degree centralization, and the emergence of highly sought-after advisors ("gurus").

- **[logistic-simulator.html](logistic-simulator.html)**
  Interactive JavaScript simulator for exploring how different behavioral parameters affect the distribution and saturation of logistic tie-formation scores in a synthetic population.

- **[LICENSE](LICENSE)**
  MIT license.

## Requirements

| Package | Purpose |
|---|---|
| `igraph` | network construction and network metrics |
| `data.table` | aggregation of simulation output |
| `foreach`, `doParallel` | parallel parameter sweep |
| `writexl` | Excel output |

The `parallel` package ships with base R. The script was checked with R 4.3.3, `igraph` 1.6.0, `data.table` 1.14.10, `foreach` 1.5.2, `doParallel` 1.0.17 and `writexl` 1.5.0. The script also accounts for the renaming of `get.edge.ids()` to `get_edge_ids()` in `igraph` 2.x. Each run also writes `sessionInfo.txt` to the output folder, recording the exact R and package versions used.

Install the packages yourself, or let the script do it:

```r
install.packages(c("igraph", "data.table", "writexl", "foreach", "doParallel"))
```

```bash
Rscript AdviceAutoregrServer.R --install-missing --lib-path=~/R/libs
```

For a fully pinned environment, [`renv`](https://rstudio.github.io/renv/) can be used (`renv::init()`, then `renv::snapshot()` to create an `renv.lock`).

## Data

The model requires the Lazega advice network adjacency matrix (`ELadv.dat`) and individual attributes (`ELattr.dat`), available here: http://elazega.fr/?page_id=609. The data are not redistributed in this repository. Place both files in a `data/` folder, or point to another folder with `--data-dir`.

## Running the model

Nothing needs to be edited in the script. Paths, the number of workers and the size of the run are command-line options:

```bash
# Quick functional test (2 parameter combinations, 2 replications, 100 iterations)
Rscript AdviceAutoregrServer.R --quick

# Full design (6,250 combinations x 20 replications x 1,000 iterations)
Rscript AdviceAutoregrServer.R --cores=40 --data-dir=data --output-dir=output
```

| Option | Default | Description |
|---|---|---|
| `--data-dir` | `data` | folder containing `ELadv.dat` and `ELattr.dat` |
| `--output-dir` | `output` | folder where results are written |
| `--output-file` | `metrics_summary.xlsx` | name of the Excel summary file |
| `--cores` | detected cores minus 1 | number of parallel workers |
| `--n-reps` | `20` | stochastic replications per parameter combination |
| `--n-iter` | `1000` | iterations per simulation |
| `--metric-every` | `10` | network metrics are computed every N iterations |
| `--seed` | none | base seed for reproducible runs |
| `--lib-path` | none | extra R library folder (e.g. `~/R/libs` on a cluster) |
| `--quick` | off | reduced design for testing |
| `--install-missing` | off | install missing R packages instead of stopping |

Run `Rscript AdviceAutoregrServer.R --help` for the full list.

### Reproducibility

With `--seed=N`, every simulation receives its own seed, so results are identical across runs and do not depend on the number of workers. Without `--seed`, runs are not seeded (as in the original experiments).

### Running on a cluster

The script uses a local socket cluster, so on a Slurm system a single-node job is enough. For example (adjust account, partition and module names to your site):

```bash
#!/bin/bash
#SBATCH --job-name=advice-abm
#SBATCH --nodes=1
#SBATCH --cpus-per-task=40
#SBATCH --time=12:00:00

Rscript AdviceAutoregrServer.R --cores=$SLURM_CPUS_PER_TASK --lib-path=~/R/libs
```

## Output

Results are saved to `<output-dir>/<output-file>`: for every parameter combination and every recorded iteration (0, 1 and then every `--metric-every` steps), the mean and standard deviation across replications of the number of gurus, number of partners among gurus, transitivity, in- and out-degree centralization, density, number of edges and modularity. `sessionInfo.txt` is written to the same folder.

The interactive simulator can be opened directly in a web browser with an internet connection.

## License

Released under the [MIT License](license.txt).

## Citation

Ancona, A., Renzini, F., Cerqueti, R., and Squazzoni, F. (2027). "_Behind the organizational chart: The emergence of 'gurus' in advice networks_", Social Networks, 88, pp. 132-146. https://doi.org/10.1016/j.socnet.2026.10.003
