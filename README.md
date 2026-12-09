# MOnalize

The substituent variation leaves a fingerprint on shapes and energies of the molecular orbitals. This tool offers a way to identify systems in which reactivity is sensitive to the specific MO-encoded effect, often missed by the HOMO-LUMO energy gap computed on the entire system for two reasons: firstly, the indexes of the relevant orbitals can vary from one substituent to another and secondly, the moieties of the molecule which don't participate in the reaction directly may contaminate the searched orbital response. 

This is why MOnalize can help explain the energy variance in systems where other classical descriptors fail.

<p align='center'>
  <img src="assets/test2.png" alt="Alt text for accessibility" width="95%">
  <br>
  <sub>Figure 1: Computational pipeline description. Detailed description is in METHODS.md.</sub>
</p>
<br>

For more details and interpretation of results, please refer to METHODOLOGY.

To run the pipeline on the test [Pyridinium Ylides & Nitrostilbenes cyclizations](https://www.researchgate.net/publication/403327441_Nonpolar_Resonance_Controls_Polar_Cycloadditions_through_Transient_Electromeric_Charge_Redistribution), 
<br>
1. **Install Goodvibes2 from https://github.com/TheorChemGroup/GoodVibes2.git**

2. **Install Miniconda** from [official website](https://www.anaconda.com/docs/getting-started/concepts/anaconda-or-miniconda)

3. **Clone the repository:**
   ```bash
   git clone https://github.com/xdzhiblavi/MOnalize.git
   cd MOnalize
   ```

4. **Create and activate the Conda environment:**<br>
   This will automatically install all required Conda packages (`mokit`, `pyscf`) and pip dependencies from `requirements.txt`:
   ```bash
   conda env create -f environment.yml
   conda activate monalize-env
   ```
5. **Navigate to the "data" folder:**
   ```bash
   cd data
   ```

6. **Run with one of three available options:** 

### Options
* `--no_fallback`: Demand data extraction from source files.
* `--allow_fallback`: Allow filling missing data from processed data in the `ready_csv` folder.
* `--superficial`: Skip data extraction and rely entirely on processed data.

Example:

```
python ../src/effect_seeker.py --no_fallback
```


To repurpose the pipeline for a different system, make sure to collect source files (only ORCA is supported) for all states with varied substituents and .fch files for the Sufficient Fragment system. Then make necessary changes to the project_configuration.py file. Please refer to `METHODS.md` for details.

