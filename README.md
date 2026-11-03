# MHETase deacylation with OpenMM and EVB

This project brings together the structures, parameterization materials, scripts, and workflow for studying the water-driven deacylation step of MHETase. The goal is to build an EVB model in OpenMM and use it to examine the reaction free-energy profile.

## Getting started

Begin with the [WT OpenMM project guide](https://github.com/ND7996/EVB_MHETase/blob/main/WT_OpenMM_Start/README.md). It introduces the project files and guides the workflow from preparing the reactant and product systems through fitting and evaluating the EVB model.

The project uses OpenMM and the EVBOpenMM source code, maintained in a separate checkout at `D:\EVBOpenMM`. The `WT_OpenMM_Start` folder contains the P3 structures, atom mapping, parameterization references, scripts, templates, proposal, and technical handoffs.

## Energetic benchmarks

The EVB results will be compared with the reported activation barrier of 18.22 kcal/mol and reaction free energy of +2.6 ± 0.07 kcal/mol. These are separate benchmarks for evaluating the calculated free-energy profile; they are not values to assign directly as EVB coupling parameters.
