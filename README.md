# Agent-Based Modeling of Advice Network Formation

This repository contains an agent-based model of organizational advice network formation, informed by Lazega's empirical network data on a corporate law firm. The model investigates how status, expertise, and homophily shape advice-seeking decisions, and how the resulting network structure feeds back into the evolution of individual status and expertise.

## Model

Agents form and dissolve directed advice-seeking ties according to a logistic decision rule accounting for differences in status and expertise, as well as homophily in age, gender, and office. Status and expertise evolve endogenously as a function of agents' incoming and outgoing ties.

## Contents

- **[AdviceAutoregrServer.R](AdviceAutoregrServer.R)**  
  R implementation of the agent-based model and a large-scale parallel parameter exploration pipeline using `igraph`, `foreach`, and 
  `doParallel`.

  The experimental design comprises:
  - 6,250 parameter combinations;
  - 20 stochastic replications per combination;
  - 125,000 simulations distributed across 40 parallel workers;
  - 1,000 iterations per simulation.

  Simulation outputs include network density, transitivity, modularity, in- and out-degree centralization, and the emergence of highly sought-after advisors ("gurus").

- **[logistic-simulator.html](logistic-simulator.html)**  
  Interactive JavaScript simulator for exploring how different behavioral parameters affect the distribution and saturation of logistic 
  tie-formation scores in a synthetic population.

## Running the model

The R implementation requires the Lazega advice network adjacency matrix (`ELadv.dat`) and individual attributes (`ELattr.dat`), which are available here: http://elazega.fr/?page_id=609. Input and output paths, the R library path, and the number of parallel workers should be adjusted to match the local computing environment.

The interactive simulator can be opened directly in a web browser with an internet connection.

## Citation 

Ancona, A., Renzini, F., Cerqueti, R., and Squazzoni, F. (2027). “_Behind the organizational chart: The emergence of 'gurus' in advice networks_”, Social Networks, 88, pp. 132-146. https://doi.org/10.1016/j.socnet.2026.10.003
