# Orbit of an asteroid, with data lineage and an information budget

An orbit fit ends in six numbers: a position and a velocity. This project fits the orbit of the near Earth asteroid (433) Eros with the Tudat library to the positions that observatories reported to the Minor Planet Center. It then takes up two questions that the fit leaves open: where the six numbers came from, and which observations decided them.

The lineage record answers the first. Every table and figure names the inputs, the settings and the software it came from, in XML (Extensible Markup Language) checked against a schema, and one command tells which results still follow from their inputs. The information budget answers the second. It measures in bits how much each observatory, and each single observation, contributed to the orbit.

The budget led to a check that the fit did not ask for. An asteroid moves, so an observatory that reports a wrong time reports, in effect, a wrong position along the path. Judged against the orbit that all other observatories fix, the positions that one survey reported between June and October 2020 fit only when their times are moved by 14 seconds.

Tudat is the astrodynamics library of Delft University of Technology. The fit follows its published example for observations of the Minor Planet Center. The lineage record, the information budget and the check of the reported times are added around it, in files of their own.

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
| Estimate, distance from the orbit of JPL (solution JPL#659), relative to the Sun | 53.5 km |
| Formal error of the position | 82.35 km |
| Formal error of the velocity | 5.90 mm/s |
| Leverage held by the 5 most informative of the 50 observatories | 47.1 percent, with 43.8 percent of the observations |
| Observatories whose reported times can be judged | 23 of 50 |
| Observatories whose reported times stand out | 1: ZTF on Palomar Mountain (I41), 19 June to 19 October 2020 |
| Time offset of those observations, against the orbit of the other 49 | 14.2 s, uncertain by 1.2 s |
| The same, against the orbit of JPL | 13.3 s, uncertain by 0.2 s |
| Lineage record | 13 products, form as the schema states, each product as recorded |

SPICE is the toolkit and file format in which NASA distributes computed orbits. The first guess of the fit is the SPICE ephemeris of Eros that ships with Tudat, moved more than a million km away on purpose. That file dates from 2010 (`codes_300ast_20100725.bsp`), so the run also asks the Horizons service of the Jet Propulsion Laboratory (JPL) for its present orbit of Eros, which rests on radar and on the NEAR Shoemaker spacecraft as well as on telescopes. The 2010 file itself lies 60.8 km from that orbit at the starting moment of the fit.

![Information about the orbit, by observatory: the most informative observatories as bars, and every observatory as one dot, information against number of observations](results/figures/information_budget/information_budget_per_observatory.png)

The most informative observatory is N31, Eden Astronomical Observatory in Lahore, with 0.765 bits from 95 observations. The Mt. Lemmon Survey (G96) reaches 0.269 bits with 24 observations, 0.011 bits each, about four times the rate of the ATLAS station on Mauna Loa (T08) with its 213 observations. Number of observations and information are different quantities, which is what panel b of the figure shows.

These bits are as good as the weights behind them. Tudat assigns to each observation the error that its observatory, its year and its star catalogue make plausible (Vereš et al. 2017). An observatory whose assigned error is smaller than its true error appears more informative than it is. The table of the budget therefore lists, beside the bits of every observatory, the scatter of its residuals and the error assumed for it. The assumed errors range from 0.5 to 1.6 arcseconds. The residuals of Lahore scatter by 0.126 arcseconds and those of ATLAS on Mauna Loa by 0.084, so for the most precise observatories the weights are cautious by about a factor of ten, and their bits are a lower estimate.

![Residuals of the orbit fit: scatter at each repetition, observed minus computed position of every observation after the fit, and the same with the reported times of one observatory moved](results/figures/residuals/residuals_of_the_orbit_fit.png)

Panel b holds a clump of 2020 that the fit could not absorb, ringed in the figure. All of it comes from one observatory. The section after this one traces it to the times that this observatory reported, and panel c shows the same fit with those times moved.

The 1,735 observations left out come from spacecraft and from observers who move. Tudat places every observatory on the Earth from the list of the Minor Planet Center and leaves out those for which that list gives no place, unless the path of each is supplied. The summary names them by observatory.

Only GitHub's computer writes into `results/`. The workflow `fit orbit from real observations` runs every test, runs `scripts/fit_orbit_from_real_observations.sh` and commits the products, with a commit message that names the code it ran. The same script run anywhere else writes into `results_of_runs_on_this_computer/`, which `.gitignore` keeps out of the repository. The summary of the latest run is [`results/reports/summary_of_the_orbit_fit.txt`](results/reports/summary_of_the_orbit_fit.txt), and the record of what came from what is [`results/lineage_record_of_the_orbit_fit.xml`](results/lineage_record_of_the_orbit_fit.xml).

## The reported times, tested against the motion of the asteroid

![Time offsets of the observatories: the offset of each of the 23 observatories with three nights or more, and for ZTF the residual against the apparent motion, both angles on one straight line through zero](results/figures/reported_times/time_offsets_of_the_observatories.png)

A wrong time has a signature that a wrong position lacks. The residual points along the apparent motion of the asteroid, grows with its speed and turns when the motion turns:

```math
\text{residual} = \text{apparent motion} \times (\text{true time} - \text{reported time})
```

One number per observatory, the time offset in seconds, then fits both angles of all its observations. The timing campaigns of the International Asteroid Warning Network use this relation on fast asteroids observed for the purpose (Farnocchia et al. 2022). Here it is applied to the observations that the fit already holds. I know the test from seismic networks, where a station whose clock is wrong reports every arrival early or late by one constant (Sens-Schönfelder 2008).

Of the 50 observatories, 23 observed on three nights or more and can be judged. For 22 of them the offset lies within 4.3 standard errors of zero, as a whole and in each period of observation. The Zwicky Transient Facility on Palomar Mountain (ZTF, code I41) stands out:

| Observations of ZTF | Time offset | Scatter against the orbit of the others, as reported | With its times moved by the offset |
|---|---|---|---|
| 19 June to 19 October 2020, 95 observations on 22 nights | +14.2 s, uncertain by 1.2 s | 0.356 arcseconds | 0.064 arcseconds |
| 24 November to 2 December 2021, 15 observations on 3 nights | -0.5 s, uncertain by 1.7 s | 0.080 arcseconds | 0.079 arcseconds |

A positive offset means that the asteroid stood at the measured place later than the reported time says. Panel b shows why one number is enough. While right ascension ran at about 2 arcseconds per minute, declination slowed, stopped and turned back, and the residuals of both angles follow one straight line through zero. The 15 observations of late 2021 lie on the line of no offset.

Against the orbit fitted to all observatories, the 95 observations scatter by 0.307 arcseconds (the rings in panel b of the residual figure), less than the 0.356 of the table. They pull that orbit towards themselves and hide part of their own error in it, which is why each observatory is judged against the others.

Two questions decide whether such a number can be trusted, and the code answers both.

The first is whose orbit judges. ZTF contributes 110 observations, and they pull the fitted orbit towards their own error. Each observatory is therefore compared with the orbit that all the others fix. No second fit is needed for that: at the end of a least squares fit, leaving out a group of rows changes the six numbers by an amount that follows from the design matrix alone. On these observations the shortcut and a real second fit without ZTF agree to 0.1 m. Against the orbit of JPL, which owes nothing to this project, the same 95 observations give +13.3 s, uncertain by 0.2 s. In the same weeks and against the same orbit, ATLAS on Mauna Loa gives -1.4 s (uncertain by 0.7), the Catalina Sky Survey -4.1 s (1.6) and MASTER-Tavrida -2.3 s (3.3).

The second is the uncertainty. Observations of one night share their errors, so the standard error comes from leaving out one night at a time, and the uncertainty of the orbit of the others is added to it. An observatory stands out at five such standard errors.

Without ZTF the fitted starting position moves by 121.3 km, more than its formal error of 82.35 km. With the 2020 times of ZTF moved by 14.2 s, the scatter of all residuals falls from 0.3174 to 0.3075 arcseconds (panel c of the residual figure), and in a second pass of the check no observatory stands out any more. The largest value left is 3.3 standard errors, from three nights of the Mt. Lemmon Survey.

Moving the times does not bring the starting position closer to the orbit of JPL: 53.5 km as reported, 173.0 km with the times moved. Measured with the covariance of the fit, position and velocity together, the two lie equally far from it, 3.7 formal standard errors each. The fit differs from JPL's orbit by more than its formal error either way. The model of the motion here is the simple one of the Tudat example, and I take that as its limit, stated below.

The standard exposure of ZTF lasts 30 seconds (Bellm et al. 2019), and a time stamp at the start of an exposure in place of its middle would give 15 seconds. Farnocchia et al. (2022) name that choice as a common source of such errors. The measured 14.2 s, uncertain by 1.2 s, agrees with it. Whether this is the cause, and whether it is already known, I do not know. The fit itself uses every observation as reported, and the check changes none of them.

An error of this sort is born in the header of an image, where the start of an exposure and its length are written and the middle has to be computed. My other sample project, [ccd-image-calibration-in-c](https://github.com/stefaniaursica/ccd-image-calibration-in-c), works at that end of the chain, on raw frames of OmegaCAM and their headers. Its field of standard stars was exposed for 75 seconds, so the same slip there would amount to 37.5 seconds. With a lineage that reaches from an orbit back to the header of each image, which card gave the time of an observation becomes a query. The record of this project stops earlier, at the table of the Minor Planet Center.

The method test repeats the case with a known truth. Eight made up observatories observe a known path, and the estimate ends 7.2 km from it. Then one of them reports every time 20 seconds too early. The estimate is dragged 97.3 km from the true path, and the check names that observatory alone, with 21.6 s, uncertain by 1.4 s.

The offsets of all observatories, and of each of their periods, are in [`results/data/reported_times/`](results/data/reported_times/).

## The information budget

Take the uncertainty of the orbit with all observations, and the uncertainty that would remain if one group of observations had not been made. The information of the group, in bits, is

```math
I = \frac{1}{2}\,\log_2 \frac{\det C_{\text{without the group}}}{\det C_{\text{with all observations}}}
```

where C is the covariance matrix of the six numbers. Its determinant is the squared volume of the region in which the six numbers probably lie, so one bit means that this volume is half as large with the group as without it. For Gaussian errors this is the mutual information between the group and the orbit (Lindley 1956). In the design of experiments the same determinant is the D criterion.

Nothing is inverted to compute it. With the weighted design matrix H = QR (a QR decomposition), the leverage of row i is the squared length of row i of Q. A single row carries `-1/2 * log2(1 - leverage)` bits, and a group G carries `-1/2 * log2 det(1 - Q_G' Q_G)`, a determinant of six by six numbers whatever the size of the group. The leverages of all rows add up to six, the number of parameters, and the program checks this at every run.

It also checks that the formal errors computed from its own design matrix and weights equal those that Tudat returns, so that the budget rests on the same weights as the fit. The largest relative difference lay between 2e-13 and 2e-12 in every run so far, on GitHub's computers and in my Codespace, and the check accepts up to 1e-06. Its last digits depend on the processor.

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

The first command makes the Python environment with Tudat inside the project folder, runs the tests and runs the method test. Tudat keeps the tables it reads, 2.1 GB, in the home folder and outside the environment, and the same command fetches them where they are missing. The second is the real run on Eros. Each explains its steps while it runs. On GitHub the same real run starts from the tab Actions, workflow `fit orbit from real observations`, button Run workflow.

Without the scripts:

```
conda env create --prefix ./python_environment_with_tudat --file environment.yml
conda activate ./python_environment_with_tudat
python -m pytest
PYTHONPATH=src python -m orbit_fit_with_lineage method-test
PYTHONPATH=src python -m orbit_fit_with_lineage fit
PYTHONPATH=src python -m orbit_fit_with_lineage verify
```

The method test runs the whole chain on simulated observations of a known path, made by eight made up observatories. With `--wrong-clock EEE=20` one of them reports every time 20 seconds too early, and the run succeeds only if the check of the reported times names that observatory alone. The set up script runs both. They test the method. No result reported in this file comes from them.

## How it is checked

[![tests](https://github.com/stefaniaursica/asteroid-orbit-fit-with-data-lineage/actions/workflows/test.yml/badge.svg)](https://github.com/stefaniaursica/asteroid-orbit-fit-with-data-lineage/actions/workflows/test.yml)
[![fit orbit from real observations](https://github.com/stefaniaursica/asteroid-orbit-fit-with-data-lineage/actions/workflows/fit_orbit_from_real_observations.yml/badge.svg)](https://github.com/stefaniaursica/asteroid-orbit-fit-with-data-lineage/actions/workflows/fit_orbit_from_real_observations.yml)

GitHub runs the tests on Linux and on macOS at every push.

| Test file | What it shows |
|---|---|
| `tests/test_information_budget.py` | answers known by hand, such as 0.2075 bits for each of four equal measurements. The fast formula equals the definition with two determinants, the bits do not depend on the units of the parameters, a group without which the orbit cannot be fitted has infinite bits, and wrong input is refused |
| `tests/test_lineage_record.py` | a record survives writing and reading. A changed, missing or edited input is noticed, and everything derived from it is reported out of date. `xmllint` accepts a written record and refuses damaged ones |
| `tests/test_time_offsets_of_observatories.py` | on made up fits with a known answer: a clock error is found in the right observatory and with the right size, a period with the error is told apart from a period without it, no observatory stands out when every clock is right, leaving a group out by the shortcut equals a second fit without it, and the error between nights grows when the observations of a night share their error |
| `tests/test_orbit_fit_on_simulated_observations.py` | from a first guess more than a million km off, the fit returns to a known path within 1 km when the observations have no error. With errors, the estimate lies within its formal errors. The apparent motion equals the change of the computed angle with time. The whole run writes a record that verifies, one added line in the observations is noticed down to the figures, and a clock made wrong by 20 seconds is found. The answer of JPL Horizons is read in metres with its solution number |
| `tests/test_printout_and_account_of_observations.py` | what Tudat writes by itself is collected and shown under a label, and the terminal is given back after an error. The account of the observations names every observatory left out and says so when the numbers do not add up |
| `tests/test_figures.py` | the figures are written in the stated size, the same numbers give the same PDF byte for byte, and the codes beside close dots do not overlap |
| `tests/test_data_files_of_tudat.py` | on 1 January 2027 GitHub restored a stored Python environment of 708 MB on its Linux computer. The 2.1 GB of tables that Tudat reads lie outside the environment, in the home folder, and were absent. The tests ended after 28 seconds with exit code 134: the process was aborted from inside Tudat, and no line of the log named the missing file. On macOS the same tests passed. Every run now looks for the tables first and fetches them where they are missing. In this test a second Python, started with an empty home folder, ends with exit status 1 and names the missing file and the command that fetches it |

## Decisions and their reasons

| Decision | Reason |
|---|---|
| The fit follows a published example | Bodies, forces, integrator and first guess are those of the Tudat example "Estimation with MPC", so the result can be compared with it. |
| Fingerprints in place of file dates | A product is identified by the SHA-256 checksum of its content. A file that was copied is still the same product, and a file with one changed digit is another. |
| Parents before children | A record can only be built in the order of derivation, which makes a circular derivation impossible. |
| The schema carries rules as well as form | Identifiers that occur once and parents that exist are stated in the XSD (XML Schema Definition). |
| Every observation is accounted for | The printout and the summary say how many observations of the span entered the fit and which observatories the others belong to. |
| The convergence is judged by the last correction | Tudat ends after the number of repetitions it was given. The run reports the last correction of the six numbers as a share of their formal errors, and says whether that is small. |
| Each observatory is judged against the orbit of the others | An observatory with many observations bends the fitted orbit towards its own error. Against the orbit of the others that pull is gone. |
| The error of a time offset comes from night to night | Observations of one night share stars, air and settings. An error that treats them as independent is too small, for ZTF by a factor of two. |
| The fit keeps every observation as reported | The check measures and reports. It moves no time in the data that the fit and the budget use. |
| Tables, figures and reports are kept apart | Each has a folder named after its subject. |
| One writer for the published results | A run at home cannot overwrite the published numbers, and each of them can be traced to one commit and one moment of download. |

## Limits

The model of the motion is the simple one of the example: point masses and one relativistic term. The estimate lies 3.7 formal standard errors from the orbit of JPL, so something in this model, or in the weights, is not yet right at the level of some tens of km. Observations from spacecraft and from observers who move are left out. The check of the reported times judges observatories with three nights or more, and a clock error smaller than a few seconds stays below what Eros, at 1 to 2 arcseconds per minute, can show. The orbit of JPL is asked at each run and changes when JPL updates its solution. The weights of the observations are those that Tudat assigns, and the budget is as good as these weights. The information measure assumes Gaussian errors and the linearisation of the fit at its solution. The positions of the observatories are fetched from the Minor Planet Center at each run. The ephemeris files of Tudat enter the record through the version of Tudat and have no fingerprints of their own.

## Open questions

- Is the offset of ZTF in 2020 known to the survey or to the Minor Planet Center, and do other objects that I41 observed in those months show it? A second asteroid would tell a clock from an orbit.
- Why does the estimate lie 3.7 formal standard errors from the orbit of JPL: the forces that the simple model leaves out, or the weights?
- Lahore gives the most information with 95 observations, and its residuals scatter nine times less than its assumed error. Would weights learned from the residuals themselves change which observatory leads?
- How far back should a lineage record reach to be worth its upkeep: to the star catalogue, to the image, to the shutter?

## Layout of the repository

```
src/orbit_fit_with_lineage/
    information_budget.py       bits and leverage of observations and observatories
    lineage_record.py           the data model, its XML, the verification
    orbit_fit_with_tudat.py     the fit, following the Tudat example, and the apparent motion
    time_offsets_of_observatories.py   the check of the reported times
    observations_from_mpc.py    the observations of the Minor Planet Center, the orbit of JPL Horizons
    whole_run.py                the steps of one run, from observations to verified record
    figures.py                  the three figures, with their typefaces in typefaces_for_figures/
    printing.py                 one look for every printout
    data_files_of_tudat.py      a look for the tables that Tudat reads, before Tudat is imported
    __main__.py                 the command line: fit, method-test, verify
schema/                         lineage_record.xsd
tests/                          the tests named above
scripts/                        one command to set up and test, one for the real run, one that fetches Tudat's tables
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
- Farnocchia, D., Reddy, V., Bauer, J. M., and others 2022. International Asteroid Warning Network timing campaign: 2019 XS. The Planetary Science Journal 3, 156. https://doi.org/10.3847/PSJ/ac7224
- Sens-Schönfelder, C. 2008. Synchronizing seismic networks with ambient noise. Geophysical Journal International 174, 966. https://doi.org/10.1111/j.1365-246X.2008.03842.x
- Bellm, E. C., Kulkarni, S. R., Graham, M. J., and others 2019. The Zwicky Transient Facility: system overview, performance, and first results. Publications of the Astronomical Society of the Pacific 131, 018002. https://doi.org/10.1088/1538-3873/aaecbe
- JPL Horizons, Solar System Dynamics Group, Jet Propulsion Laboratory: https://ssd.jpl.nasa.gov/horizons/

## How this was made

I set the aim and chose what to build. I ran everything myself, on real observations, and read each result. The fit follows the published Tudat example. The lineage record, the information budget and the check of the reported times were proposed and drafted by an AI coding assistant, like the rest of the code, to my brief. Python is my language, on seismic data. Tudat and orbit fits are new to me.

Stefania Ursica, 2026. Released under the MIT License (file `LICENSE`). The typefaces of the figures, Cormorant Garamond and Jost, are bundled under the SIL Open Font License.
