# Reading guide for the code

This guide follows one run from the observations to the verified record, file by file. For each part it gives what it does, why it is written that way, and one question a reviewer could ask. Reading it with the source open takes about two hours.

## The path of a run

```
Minor Planet Center                         observations_from_mpc.py
   │  download, keep the span of time, weights and debiasing by Tudat
   ▼
observation collection of Tudat
   │  fit_and_report, fit_orbit             whole_run.py, orbit_fit_with_tudat.py
   ▼
OrbitFit: estimate, residuals, design matrix, weights
   │  account_for_every_observation         whole_run.py: where every observation of the span went
   │  tables_of_the_fit                     whole_run.py, information_budget.py
   ▼
tables: orbit, residuals, information of every observation and observatory
   │  draw_residuals, draw_information_budget         figures.py
   ▼
figures and summary
   │  write_products, verify_record         whole_run.py, lineage_record.py
   ▼
lineage record in XML, checked against the schema, verified once
```

## Six ideas the code rests on

| Idea | In one sentence |
|---|---|
| state | position and velocity at one moment, six numbers; with the forces known, they fix the whole path |
| residual | observed angle minus the angle the current path predicts |
| least squares | change the six numbers so that the sum of the squared residuals, each divided by its expected error squared, becomes smallest |
| design matrix | one row per measured angle, one column per number of the state: how much that angle changes per unit change of that number |
| weight | one divided by the squared expected error of a measurement; a precise measurement counts more |
| covariance | the uncertainty of the six numbers and how their errors go together; for least squares it is the inverse of H' H, with H the weighted design matrix |

## information_budget.py

**`orthonormal_factor`** decomposes the weighted design matrix as H = Q R and returns Q. Every column is first brought to unit length, because positions in metres and velocities in metres per second differ by many powers of ten. It refuses a matrix whose columns are linearly dependent.
*Question:* why QR and not the covariance matrix itself? Forming H' H squares the spread between large and small numbers, and inverting it loses digits. QR works on H directly.

**`leverage_of_each_row`** returns the squared length of every row of Q. The leverage of a row says how strongly that one measurement pulls the fit towards itself: 0 means not at all, 1 means the fit passes exactly through it. All leverages add up to the number of parameters, and the function stops if they do not.

**`bits_of_each_row`** turns a leverage h into `-1/2 * log2(1 - h)` bits.
*Question:* where does this formula come from? Removing one row changes the determinant of H' H by the factor (1 - h); the information is half the binary logarithm of the ratio of the two determinants.

**`bits_of_group`** does the same for many rows at once, through the six by six matrix `1 - Q_G' Q_G`. It returns infinity when the rest of the observations could not determine the orbit without the group.

**`information_of_each_group`** applies this to every label, for example every observatory, and returns the groups sorted by their bits, each with its share of leverage.
*Question:* why do the bits of all observatories not add up to a total? Because observatories overlap in what they know. If two of them observed the same nights equally well, removing either costs little, removing both costs much.

**`total_information_in_bits`** measures all observations together against a stated prior. It is the only number of the file that depends on a prior.

## lineage_record.py

**`Product`** is one thing the project made or received: identifier, kind, description, fingerprint, file, parameters, parents.

**`LineageRecord._add`** enforces the two rules of the data model while a record is built: no identifier twice, and no parent that is not in the record yet. Because parents must come first, a circular derivation cannot be written down.

**`add_file_product`, `add_settings_product`** compute the fingerprint, of the file or of the settings written as text.

**`ancestors_of`** lists everything a product rests on.

**`verify`** walks through the products in order and gives each a state. A product whose own fingerprint is as recorded is still OUT OF DATE when any parent is CHANGED, MISSING or OUT OF DATE; because parents come first in the list, one pass is enough.
*Question:* what does the record not protect against? Against a change that leaves no trace in a recorded file: a different ephemeris file inside Tudat, for example. The record names the version of Tudat, not the fingerprint of every file inside it.

**`write_xml`, `read_xml`** go to XML and back; reading passes every product through the same rules as building.

**`check_against_schema`** calls `xmllint`. The schema repeats the two rules with `xs:key` and `xs:keyref`, so a record edited by hand is caught by any XML tool.

## observations_from_mpc.py

**`download_observations`** asks the Minor Planet Center for every reported position of one asteroid, through the interface of Tudat, and keeps those inside the span of time.

**`observations_without_a_place_on_earth`** counts, per observatory, the observations that Tudat leaves out of the fit. Tudat places every observatory on the Earth from the list of the Minor Planet Center. An observatory for which that list gives no longitude is a spacecraft or an observer who moves.
*Question:* why are these observations left out? Using them needs the path of the spacecraft or of the observer at every moment, which this project does not supply. The count is printed and enters the summary, so that the numbers of the span and of the fit can be reconciled.

**`as_observation_collection`** hands the batch to Tudat, with the weights and the corrections of star catalogues switched on.

## orbit_fit_with_tudat.py

**`FitSettings`** holds every choice of the fit and can write itself as text for the record.

**`create_solar_system`** makes Sun, planets and Moon with the default properties of Tudat.

**`_acceleration_models`, `_propagator`, `_estimator`** set up forces, integrator and estimator as the Tudat example does.

**`perturbed_first_guess`** moves the ephemeris state by up to a million km and 100 m/s, so that the fit starts far from the answer.

**`fit_orbit`** runs the least squares repetitions and collects what Tudat returns in an `OrbitFit`.

**`OrbitFit.largest_disagreement_with_tudat_covariance`** recomputes the formal errors from design matrix and weights and compares them with those of Tudat.
*Question:* why is this check needed? The budget multiplies each row of the design matrix by the square root of its weight. If Tudat meant something else by "weight", every bit would be wrong while every number still looked plausible. The check ties the budget to the fit.

**`simulate_observations`** makes observations of a known path for the tests.

## whole_run.py

**`residuals_on_the_sky`** multiplies the residuals in right ascension by the cosine of the declination, because a step in right ascension is shorter on the sky near the poles.

**`fit_and_report`** runs the fit, shows under a label what Tudat itself wrote, and reports the last correction of the six numbers as a share of their formal errors.
*Question:* how is it known that six repetitions were enough? Tudat stops after the number of repetitions it was given and says "Maximum number of iterations reached". Each repetition moves the six numbers. When the last move is far smaller than their formal errors, a further repetition would change nothing that the observations can tell. The limit used is one percent of the formal error.

**`account_for_every_observation`** says how many observations of the span entered the fit and which observatories the others belong to, and returns the same account as lines for the summary. It says so when the numbers do not add up.

**`tables_of_the_fit`** brings the two rows of each observation, right ascension and declination, together again, and computes leverage and bits of every observation and every observatory.

**`write_products`** writes tables, figures and summary, then builds the lineage record in the order of derivation and checks it against the schema.

**`verify_record`** reads a record and prints the state of every product.

**`run_on_real_observations`, `run_on_simulated_observations`** are the two complete runs.

## printing.py

**`say_title`, `say_section`, `say_fact`, `say_good`, `say_watch`, `say_problem`** give every printout one look.

**`lines_of_a_compiled_library_collected`** points the standard output at a temporary file for the length of a block and gives it back afterwards, also after an error.
*Question:* why is this needed? Tudat is written in C++ and writes its lines straight to the terminal, past Python. Python cannot catch them in the usual way, so the output is redirected one level below, where the operating system hands out the terminal.

## figures.py

**`Page`** is one figure with its title, the description of the run and one line of notes, measured in inches from the lower left corner. Its method `legend_of_dots` puts a legend above the right end of a panel and shrinks it until it keeps clear of the panel title.

**`draw_residuals`** draws the scatter at each repetition and the residuals after the fit. A value beyond the frame is drawn at the edge of the frame as a triangle that points outwards, and the line of notes says how many there are.

**`draw_information_budget`** draws the most informative observatories as bars with their numbers in columns beside them, and every observatory as one dot, information against number of observations.

**`_label_dots_without_overlap`** writes a code beside each of the most informative dots, at the first place around the dot where it meets neither another code nor another of these dots.

## The tests

**`tests/test_information_budget.py`** checks the arithmetic against answers known by hand and against the definition.

**`tests/test_lineage_record.py`** checks the rules of the data model and the schema.

**`tests/test_orbit_fit_on_simulated_observations.py`** checks the fit and the whole run on a path that is known.

**`tests/test_printout_and_account_of_observations.py`** checks the collector of Tudat's lines and the account of the observations on made up cases with a known answer.

**`tests/test_figures.py`** checks what a program can check about a figure: its files, its size, that the same numbers give the same PDF, and that codes beside close dots do not overlap.
