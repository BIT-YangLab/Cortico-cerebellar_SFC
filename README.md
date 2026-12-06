# Cortico-cerebellar_SFC

Code of article **Structural and molecular constraints of human cortico-cerebellar functional integration**

## Overview

The cerebellum interacts extensively with the cerebral cortex to support distributed sensorimotor and cognitive functions, yet how anatomical connectivity constrains cortico-cerebellar functional organization remains unclear. Here, we integrate diffusion and resting-state functional magnetic resonance imaging data from 1,064 adults in the Human Connectome Project with network communication models to characterize cortico-cerebellar structure–function coupling (SFC). We find that cortex-to-cerebellum SFC is strongest in higher-order association cortices, particularly frontoparietal regions, in contrast to the predominance of cortex-to-cortex SFC in sensory cortices. This dissociation reveals distinct organizational  principles of structure–function relationships within the cerebral cortex and across cortico-cerebellar circuits. Computational modeling further showed that incorporating neurotransmitter distributions, especially acetylcholine-related markers, significantly improved predictions of cortico-cerebellar functional connectivity. Comparative analyses in macaques revealed divergent cortex-to-cerebellum SFC patterns, suggesting exploratory cross-species differences of these pathways. These findings link structural and molecular features to cortico-cerebellar integration, shedding light on cerebellar contributions to cortical computation.

![Figure1](figures/Figure1_clip.png)

## Repository Structure

- `results/`: data and results of the analyses
- `figures/`: figures of the article
- `src/`: computation scripts
- `src_plot_figs/`: plotting scripts for the figures

## Software Dependencies

- [neuromaps](https://netneurolab.github.io/neuromaps/usage.html)
- [BrainSpace Toolbox](https://brainspace.readthedocs.io/en/latest/)
- [FMRIB Software Library (FSL)](https://fsl.fmrib.ox.ac.uk/fsl/docs/index.html)
- [Connectome Workbench](https://humanconnectome.org/software/connectome-workbench)
- [ENIGMA Toolbox](https://enigma-toolbox.readthedocs.io/en/latest/pages.html)
