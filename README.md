# boom, bust, burn
repo for SEFS 508 final project: Rainfall Variability, Vegetation Patterning, and Wildfire Spread in a Coupled Semi-Arid Grassland Model

## abstract

*Background and aims.* Semi-arid grasslands are damaged by wildfires every year, and increasing rainfall seasonality (wetter wet seasons and drier dry) increases that damage. We built a model to explicitly link the two, and test how different precipitation regimes impact wildfire spread.

*Methods.* We discretized an existing hydrology-plant density model, and adapted it to accept a changing rainfall regime instead of static. Then, we overlaid a wildfire cellular automaton to predict wildfire spread given the current state. 

*Key results.* Increasing seasonality in precipitation was linked to increased wildfire spread. Precipitation regimes with "normal" seasonality, despite differences in mean precipitation, had very similar wildfire spread. 

*Conclusions.* Thus spread dynamics are more heavily influenced by seasonality than mean rainfall, making seasonality an important feature to consider when planning for fire management in semi-arid grasslands. 

*Key words:* Climate change, rainfall, semi-arid grasslands, wildfire, cellular automata

## quick guide

- code is found in "code" folder
    - two types of scripts: .jl and .ipynb
    - all model code and functions may be found in one of the three .jl scripts
        - rainfall.jl: generate various rainfall regimes
        - rietkerk.jl: reconstructing the model from Rietkerk et al. (2002), as well as my extensions
        - wildfire_v3.jl: running wildfire simulations on simulation results from rietkerk.jl
    - all testing and exact results are in .ipynb scripts
- note: simulation results must be generated on home computer, as they are too big for github
