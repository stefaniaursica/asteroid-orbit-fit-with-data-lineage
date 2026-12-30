# Orbit of an asteroid, with data lineage and an information budget

An orbit fit ends in six numbers: a position and a velocity. This project fits the orbit of the near Earth asteroid (433) Eros with the Tudat library to the positions that observatories reported to the Minor Planet Center. It then takes up two questions that the fit leaves open: where the six numbers came from, and which observations decided them.

The lineage record answers the first. Every table and figure names the inputs, the settings and the software it came from, in XML (Extensible Markup Language) checked against a schema, and one command tells which results still follow from their inputs. The information budget answers the second. It measures in bits how much each observatory, and each single observation, contributed to the orbit.

Tudat is the astrodynamics library of Delft University of Technology. The fit follows its published example for observations of the Minor Planet Center. The lineage record and the information budget are added around it, in files of their own.

## Results on real observations

Asteroid (433) Eros, positions reported between 1 January 2018 and 1 July 2023.

| Quantity | Measured |
|---|---|
| Observations in the span | 3,116 |
| Observations in the fit | 1,381, two angles each, from 50 observatories |
| Left out of the fit | 1,735, from observatories without a fixed place on the Earth |
| First and last observation in the fit | 1 May 2018 and 27 June 2023 |
| Scatter of the residuals for the first guess | 6,169 arcseconds |
| Scatter of the residuals after the fit | 0.3174 arcseconds |
| First guess, distance from the SPICE ephemeris | 1,148,355 km |
| Estimate, distance from the SPICE ephemeris | 32.76 km |
| Formal error of the position | 82.35 km |
| Formal error of the velocity | 5.90 mm/s |
| Leverage held by the 5 most informative of the 50 observatories | 47.1 percent, with 43.8 percent of the observations |
| Lineage record | 9 products, form as the schema states, each product as recorded |

SPICE is the toolkit and file format in which NASA distributes computed orbits. Its ephemeris of Eros is the reference here. The first guess of the fit is that ephemeris, moved more than a million km away on purpose, and the distance between estimate and ephemeris shows how far the fit came back.

![Information about the orbit, by observatory: the most informative observatories as bars, and every observatory as one dot, information against number of observations](results/figures/information_budget/information_budget_per_observatory.png)

The most informative observatory is N31, Eden Astronomical Observatory in Lahore, with 0.765 bits from 95 observations. The Mt. Lemmon Survey (G96) reaches 0.269 bits with 24 observations, 0.011 bits each, about four times the rate of the ATLAS station on Mauna Loa (T08) with its 213 observations. Number of observations and information are different quantities, which is what panel b of the figure shows.

These bits are as good as the weights behind them. Tudat assigns to each observation the error that its observatory, its year and its star catalogue make plausible (Vereš et al. 2017). An observatory whose assigned error is smaller than its true error appears more informative than it is. The table of the budget therefore lists the scatter of the residuals of every observatory beside its bits.

![Residuals of the orbit fit: scatter at each repetition, and observed minus computed position of every observation after the fit](results/figures/residuals/residuals_of_the_orbit_fit.png)

The 1,735 observations left out come from spacecraft and from observers who move. Tudat places every observatory on the Earth from the list of the Minor Planet Center and leaves out those for which that list gives no place, unless the path of each is supplied. The summary names them by observatory.

Only GitHub's computer writes into `results/`. The workflow `fit orbit from real observations` runs every test, runs `scripts/fit_orbit_from_real_observations.sh` and commits the products, with a commit message that names the code it ran. The same script run anywhere else writes into `results_of_runs_on_this_computer/`, which `.gitignore` keeps out of the repository. The summary of the latest run is [`results/reports/summary_of_the_orbit_fit.txt`](results/reports/summary_of_the_orbit_fit.txt), and the record of what came from what is [`results/lineage_record_of_the_orbit_fit.xml`](results/lineage_record_of_the_orbit_fit.xml).

## The information budget

Take the uncertainty of the orbit with all observations, and the uncertainty that would remain if one group of observations had not been made. The information of the group, in bits, is

```math
I = \frac{1}{2}\,\log_2 \frac{\det C_{\text{without the group}}}{\det C_{\text{with all observations}}}
```

where C is the covariance matrix of the six numbers. Its determinant is the squared volume of the region in which the six numbers probably lie, so one bit means that this volume is half as large with the group as without it. For Gaussian errors this is the mutual information between the group and the orbit (Lindley 1956). In the design of experiments the same determinant is the D criterion.

Nothing is inverted to compute it. With the weighted design matrix H = QR (a QR decomposition), the leverage of row i is the squared length of row i of Q. A single row carries `-1/2 * log2(1 - leverage)` bits, and a group G carries `-1/2 * log2 det(1 - Q_G' Q_G)`, a determinant of six by six numbers whatever the size of the group. The leverages of all rows add up to six, the number of parameters, and the program checks this at every run.

It also checks that the formal errors computed from its own design matrix and weights equal those that Tudat returns, so that the budget rests on the same weights as the fit. In the run above the largest relative difference was 2.47e-13.

Bits of different observatories do not add up, because observatories overlap in what they tell. The shares of leverage add up to 100 percent. Both are reported.

## The lineage record

```xml
<lineageRecord schemaVersion="1" title="..." created="...">
  <software>
    <component name="tudatpy" version="1.1.0" />
    ...
  </software>
  <product id="observations" kind="observation table" file="results/data/observations/..." sha256="...">
    <description>Every position of the asteroid reported to the Minor Planet Center ...</description>
    <parameter name="moment_of_download_utc" value="..." />
  </product>
  <product id="orbit_estimate" kind="orbit estimate" file="results/data/orbit/..." sha256="...">
    <description>Position and velocity of the asteroid at the start of the computed path ...</description>
    <derivedFrom product="observations" />
    <derivedFrom product="model_of_the_motion" />
  </product>
  ...
</lineageRecord>
```

`python -m orbit_fit_with_lineage verify` recomputes the fingerprint of every file and reports each product as unchanged, CHANGED, MISSING or OUT OF DATE. A product is out of date when it is itself as recorded while something it was derived from, directly or through other products, is changed or missing. Run in a copy of this repository, the command compares the published products in `results/` with the fingerprints in their record.

The schema `schema/lineage_record.xsd` states by itself that identifiers occur once and that every parent named exists in the record, so any XML tool in any language can check both.

The idea is that of the Astro-WISE information system, in which every data product keeps the link to what it was made from (Begeman et al. 2013). Here it is reduced to what one orbit fit needs.

## Building and running

```
bash scripts/set_up_and_test_everything.sh
bash scripts/fit_orbit_from_real_observations.sh
```

The first command makes the Python environment with Tudat inside the project folder, runs the tests and runs the method test. The second is the real run on Eros. Each explains its steps while it runs. On GitHub the same real run starts from the tab Actions, workflow `fit orbit from real observations`, button Run workflow.

Without the scripts:

```
conda env create --prefix ./python_environment_with_tudat --file environment.yml
conda activate ./python_environment_with_tudat
python -m pytest
PYTHONPATH=src python -m orbit_fit_with_lineage method-test
PYTHONPATH=src python -m orbit_fit_with_lineage fit
PYTHONPATH=src python -m orbit_fit_with_lineage verify
```

The method test runs the whole chain on simulated observations of a known path, made by eight made up observatories. It tests the method. No result reported in this file comes from it.

## How it is checked

[![tests](https://github.com/stefaniaursica/asteroid-orbit-fit-with-data-lineage/actions/workflows/test.yml/badge.svg)](https://github.com/stefaniaursica/asteroid-orbit-fit-with-data-lineage/actions/workflows/test.yml)
[![fit orbit from real observations](https://github.com/stefaniaursica/asteroid-orbit-fit-with-data-lineage/actions/workflows/fit_orbit_from_real_observations.yml/badge.svg)](https://github.com/stefaniaursica/asteroid-orbit-fit-with-data-lineage/actions/workflows/fit_orbit_from_real_observations.yml)

GitHub runs the tests on Linux and on macOS at every push.

| Test file | What it shows |
|---|---|
| `tests/test_information_budget.py` | answers known by hand, such as 0.2075 bits for each of four equal measurements. The fast formula equals the definition with two determinants, the bits do not depend on the units of the parameters, a group without which the orbit cannot be fitted has infinite bits, and wrong input is refused |
| `tests/test_lineage_record.py` | a record survives writing and reading. A changed, missing or edited input is noticed, and everything derived from it is reported out of date. `xmllint` accepts a written record and refuses damaged ones |
| `tests/test_orbit_fit_on_simulated_observations.py` | from a first guess more than a million km off, the fit returns to a known path within 1 km when the observations have no error. With errors, the estimate lies within its formal errors. The whole run writes a record that verifies, and one added line in the observations is noticed down to the figures |
| `tests/test_printout_and_account_of_observations.py` | what Tudat writes by itself is collected and shown under a label, and the terminal is given back after an error. The account of the observations names every observatory left out and says so when the numbers do not add up |
| `tests/test_figures.py` | both figures are written in the stated size, the same numbers give the same PDF byte for byte, and the codes beside close dots do not overlap |

## Decisions and their reasons

| Decision | Reason |
|---|---|
| The fit follows a published example | Bodies, forces, integrator and first guess are those of the Tudat example "Estimation with MPC", so the result can be compared with it. |
| Fingerprints in place of file dates | A product is identified by the SHA-256 checksum of its content. A file that was copied is still the same product, and a file with one changed digit is another. |
| Parents before children | A record can only be built in the order of derivation, which makes a circular derivation impossible. |
| The schema carries rules as well as form | Identifiers that occur once and parents that exist are stated in the XSD (XML Schema Definition). |
| Every observation is accounted for | The printout and the summary say how many observations of the span entered the fit and which observatories the others belong to. |
| The convergence is judged by the last correction | Tudat ends after the number of repetitions it was given. The run reports the last correction of the six numbers as a share of their formal errors, and says whether that is small. |
| Tables, figures and reports are kept apart | Each has a folder named after its subject. |
| One writer for the published results | A run at home cannot overwrite the published numbers, and each of them can be traced to one commit and one moment of download. |

## Limits

The model of the motion is the simple one of the example: point masses and one relativistic term. Observations from spacecraft and from observers who move are left out. The weights of the observations are those that Tudat assigns, and the budget is as good as these weights. The information measure assumes Gaussian errors and the linearisation of the fit at its solution. The positions of the observatories are fetched from the Minor Planet Center at each run. The ephemeris files of Tudat enter the record through the version of Tudat and have no fingerprints of their own.

## Layout of the repository

```
src/orbit_fit_with_lineage/
    information_budget.py       bits and leverage of observations and observatories
    lineage_record.py           the data model, its XML, the verification
    orbit_fit_with_tudat.py     the fit, following the Tudat example
    observations_from_mpc.py    the observations of the Minor Planet Center
    whole_run.py                the steps of one run, from observations to verified record
    figures.py                  the two figures, with their typefaces in typefaces_for_figures/
    printing.py                 one look for every printout
    __main__.py                 the command line: fit, method-test, verify
schema/                         lineage_record.xsd
tests/                          the tests named above
scripts/                        one command to set up and test, one command for the real run
docs/                           a reading guide to the code
results/                        the products of the real run, written by GitHub's computer
requests_for_runs/              the file whose change starts that run
.github/workflows/              tests on Linux and macOS, the real run
```

## Sources

- Tudat, Delft University of Technology: https://docs.tudat.space. The example "Estimation with MPC": https://docs.tudat.space/en/latest/examples/estimation/estimation_with_mpc.html
- Minor Planet Center, International Astronomical Union: https://www.minorplanetcenter.net
- Lindley, D. V. 1956. On a measure of the information provided by an experiment. Annals of Mathematical Statistics 27, 986.
- Begeman, K., Belikov, A. N., Boxhoorn, D. R., Valentijn, E. A. 2013. The Astro-WISE datacentric information system. Experimental Astronomy 35, 1.
- Vereš, P., Farnocchia, D., Chesley, S. R., Chamberlin, A. B. 2017. Statistical analysis of astrometric errors for the most productive asteroid surveys. Icarus 296, 139.
- Eggl, S., Farnocchia, D., Chamberlin, A. B., Chesley, S. R. 2020. Star catalog position and proper motion corrections in asteroid astrometry II: The Gaia era. Icarus 339, 113596.

## How this was made

I set the aim and chose what to build. I ran everything myself, on real observations, and read each result. The fit follows the published Tudat example. The lineage record and the information budget were proposed and drafted by an AI coding assistant, like the rest of the code, to my brief. Python is my language, on seismic data. Tudat and orbit fits are new to me.

Stefania Ursica, 2026. Released under the MIT License (file `LICENSE`). The typefaces of the figures, Cormorant Garamond and Jost, are bundled under the SIL Open Font License.
