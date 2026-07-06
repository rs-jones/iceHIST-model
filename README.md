# Cosmogenic-nuclide glacier/ice-sheet history model suite

Development version: **v1.0**

This Matlab model suite forward-models in situ cosmogenic-nuclide concentrations for hypothesised glacier and ice-sheet histories. It is designed for testing whether proposed exposure, burial, cover, erosion, inheritance, ice-surface, or climate-driver scenarios can explain measured cosmogenic nuclide inventories in:

- bedrock cores / depth profiles;
- surface or transect samples, such as cobbles, boulders or ideally bedrock surfaces;
- combined core + transect datasets.

The suite supports Monte Carlo (MC) scenario screening and Markov-chain Monte Carlo (MCMC) posterior exploration. A recommended workflow is to use the MC scripts first to identify plausible model families, parameter ranges and assumptions, then use `Model_MCMC.m` for probabilistic follow-up.

---

## 1. Quick start

1. Open Matlab.
2. Set the Matlab current folder to the root of the model suite, i.e. the folder containing files such as `Model_onestage_core.m`, `Model_MCMC.m`, `Functions/`, and `Measured_datasets/`.
3. Run one of the front-end scripts, for example:

```matlab
Model_onestage_core
```

or for MCMC:

```matlab
Model_MCMC
```

All front-end scripts initialise the path using:

```matlab
addpath(genpath(pwd))
```

so they should be run from the model-suite root folder, not from inside `Functions/`, `Measured_datasets/`, or a patch folder.

---

## 2. Repository structure

```text
Model suite root/
├── Model_onestage_core.m
├── Model_onestage_transect.m
├── Model_onestage_core_transect.m
├── Model_icesurface_core.m
├── Model_icesurface_transect.m
├── Model_icesurface_core_transect.m
├── Model_timeseries_core.m
├── Model_timeseries_transect.m
├── Model_timeseries_core_transect.m
├── Model_periods_core.m
├── Model_periods_transect.m
├── Model_periods_core_transect.m
├── Model_MCMC.m
├── Model_icesurface_imported_ensemble_weights.m
├── Import_timeseries.m
├── Import_ice_surface_history.m
├── Functions/
│   ├── forward-model, MC, MCMC, plotting and save functions
│   └── CronusCalc/
├── Measured_datasets/
│   ├── exampleCoreData_101426.xlsx
│   └── exampleTransectData_101426.xlsx
├── Timeseries_datasets/
│   ├── PD09_ice_vol.mat
│   ├── LR04_stack.mat
│   ├── SST_SO_stack.mat
│   └── EDC_atm_temp.mat
├── IceSurface_input_histories/
│   └── exampleIceSurfaceEnsemble.csv
├── IceSurface_datasets/
│   └── exampleIceSurfaceEnsemble.mat
└── Results/
```

### Main folders

| Folder | Purpose |
|---|---|
| `Functions/` | Shared model functions, production calculations, MC wrappers, MCMC samplers, plotting, result-saving, and diagnostics. |
| `Functions/CronusCalc/` | Bundled CRONUScalc-style production/scaling functions used by the suite. |
| `Measured_datasets/` | Example cosmogenic-nuclide measured-data spreadsheets. User datasets can be placed here. |
| `Timeseries_datasets/` | Example `.mat` time-series drivers used by the TimeSeries model family. |
| `IceSurface_input_histories/` | Example external ice-surface history input files, before import to `.mat`. |
| `IceSurface_datasets/` | Imported `.mat` ice-surface histories or ensembles. |
| `Results/` | Default output folder for saved `.mat` results and figures. |

---

## 3. Model families

The suite contains four main model families, each available for core, transect and combined core+transect data.

### 3.1 OneStage

**Purpose:** Tests deliberately simple one-stage exposure/burial scenarios.

Use this family when the hypothesis can be represented as a small number of transition parameters, such as exposure followed by burial, or a simple thinning history.

Front ends:

```matlab
Model_onestage_core
Model_onestage_transect
Model_onestage_core_transect
```

Main modes:

| Mode | Description |
|---|---|
| `cover_mode = 'constant'` | One transition between exposure and burial. A constant cover depth is applied during the buried interval. |
| `cover_mode = 'linear_thinning'` | A simple linear ice-surface or cover-thinning history is used to calculate time-varying cover depth. |

Common sampled or bounded parameters include:

- `start_time_bnds`
- `final_duration_bnds`
- `cover_depth_bnds`
- `thinning_rate_bnds`
- `thinning_end_bnds`
- optional snow depth
- optional subaerial and subglacial erosion
- optional inherited inventories.

---

### 3.2 IceSurface

**Purpose:** Tests explicit ice-surface elevation histories.

This family converts an ice-surface elevation history into sample-specific cover depth and exposure/burial histories using:

```text
cover depth = max(0, ice-surface elevation - sample/site elevation)
```

This is the most physically direct model family for testing ice-surface lowering, thickening, lowstands, or imported ice-sheet model histories.

Front ends:

```matlab
Model_icesurface_core
Model_icesurface_transect
Model_icesurface_core_transect
```

Main modes:

| Mode | Description |
|---|---|
| `ice_history_mode = 'linear_thinning'` | Linear ice-surface thinning from an initial to final state. |
| `ice_history_mode = 'multistage_piecewise'` | Piecewise multi-stage ice-surface evolution with stage durations and thinning/thickening rates. |
| `ice_history_mode = 'cyclic_curve'` | Cyclic or oscillatory ice-surface histories. |
| `ice_history_mode = 'imported'` | Uses external ice-surface histories imported from `.csv`, `.txt`, `.xlsx`, or `.mat` files. |

For imported ensemble histories, use:

```matlab
Model_icesurface_imported_ensemble_weights
```

rather than random-walk MCMC. This evaluates each fixed imported history once, calculates a likelihood, assigns a posterior weight and ranks the ensemble members.

Important IceSurface assumptions:

- The ice-surface elevation and sample elevation/position must use the same vertical datum.
- For vertical transects, the spreadsheet `position` column is treated as sample elevation or height relative to a common datum.
- User-facing times are in ka before present; internal calculations use years before present.

---

### 3.3 TimeSeries

**Purpose:** Converts an external time-series driver into exposure/burial histories using a threshold.

Use this family when exposure or burial is hypothesised to depend on a palaeoclimate or ice-sheet proxy, for example ice volume, benthic oxygen isotopes, sea-surface temperature, or atmospheric temperature.

Front ends:

```matlab
Model_timeseries_core
Model_timeseries_transect
Model_timeseries_core_transect
```

The model uses a driver record and threshold fraction:

```matlab
inputsMC.threshold_frac_bnds = [lower upper];
inputsMC.start_time_bnds = [lower upper];
```

Exposure/burial polarity is controlled by:

```matlab
inputsMC.data_use = 'normal';    % values above threshold = exposed
inputsMC.data_use = 'opposite';  % values below threshold = exposed
```

Example driver files in `Timeseries_datasets/` include:

| File | Description |
|---|---|
| `PD09_ice_vol.mat` | Antarctic ice-volume time series. |
| `LR04_stack.mat` | Benthic oxygen-isotope stack. |
| `SST_SO_stack.mat` | Southern Ocean sea-surface temperature stack. |
| `EDC_atm_temp.mat` | Antarctic atmospheric-temperature proxy. |

A user-created time-series file must contain a structure named `time_series` with:

```matlab
time_series.data(:,1)  = time before present, in years
time_series.data(:,2)  = driver value
time_series.name       = full descriptive name
time_series.short_name = short label for figures/files
time_series.unit       = driver-value unit
```

Use `Import_timeseries.m` to create compatible `.mat` files from `.xlsx`, `.csv` or `.txt` data.

---

### 3.4 DynamicPeriods

**Purpose:** Tests exposure/burial scenarios built from prescribed period mid-points and sampled period durations.

Use this family when geological or palaeoclimate evidence suggests repeated exposure or burial episodes at approximate times, but durations are uncertain.

Front ends:

```matlab
Model_periods_core
Model_periods_transect
Model_periods_core_transect
```

Key inputs include:

```matlab
inputsMC.expo_mids          % mid-points of exposure or burial periods, in ka BP
inputsMC.mids_type          % 'exposure' or 'burial'
inputsMC.start_time_bnds    % model start-time bounds, in ka BP
inputsMC.expo_dur_bnds      % duration bounds of specified periods, in ka
```

Optional controls include:

- `startexpo_bnds`
- `burialfrac_bnds`
- `ice_cover_depth_m`
- snow depth
- subaerial and subglacial erosion
- inherited nuclide inventories.

For transect and core+transect modes, all samples share the same dynamic exposure/burial history. Sample position is retained for plotting and optional burial-fraction logic, but this family does not derive cover from an explicit evolving ice-surface elevation.

---

## 4. Data modes

Each main family is available in three data modes.

| Data mode | Meaning | Typical use |
|---|---|---|
| `core` | Bedrock core or depth-profile samples. | Tests concentration-depth structure and burial/exposure histories at one site. |
| `transect` | Surface or transect samples. | Tests samples distributed along elevation or relative-position gradients. |
| `core_transect` | Combined core and transect data. | Applies one shared scenario to both datasets and evaluates whether it explains both. |

The combined core+transect models are scientifically useful because a scenario must fit both the depth-profile record and the surface/transect record.

---

## 5. MC and MCMC workflows

### 5.1 Monte Carlo screening

The MC front-end scripts run many independent scenarios drawn from user-specified bounds. They are useful for:

- rapidly screening broad hypothesis space;
- identifying plausible parameter ranges;
- testing alternative model families;
- generating candidate histories for figures;
- diagnosing whether a scenario family is even capable of matching the data.

Run the relevant MC script directly, for example:

```matlab
Model_icesurface_core_transect
```

Edit the `USER ACTION REQUIRED` and optional settings at the top of the script.

### 5.2 MCMC posterior exploration

`Model_MCMC.m` provides random-walk MCMC over the same main model families and modes. It should usually be used after MC screening.

Supported MCMC examples are:

```matlab
% OneStage
onestage_core_constant
onestage_transect_constant
onestage_core_transect_constant
onestage_core_linear_thinning
onestage_transect_linear_thinning
onestage_core_transect_linear_thinning

% IceSurface
icesurface_core_linear_thinning
icesurface_transect_linear_thinning
icesurface_core_transect_linear_thinning
icesurface_core_multistage
icesurface_transect_multistage
icesurface_core_transect_multistage
icesurface_core_cyclic
icesurface_transect_cyclic
icesurface_core_transect_cyclic

% TimeSeries
timeseries_core_threshold
timeseries_transect_threshold
timeseries_core_transect_threshold

% DynamicPeriods
periods_core_dynamic
periods_transect_dynamic
periods_core_transect_dynamic
```

In `Model_MCMC.m`, set:

```matlab
mcmc_example = 'icesurface_core_transect_multistage';
mcmc_run_preset = 'screening';
```

Available presets:

| Preset | Purpose |
|---|---|
| `screening` | Short diagnostic run for checking setup, acceptance and traces. |
| `inference` | Longer run suitable as a starting point for final inference. |
| `custom` | Uses example defaults plus any fields in `custom_mcmc_options`. |

Example custom settings:

```matlab
custom_mcmc_options.n_chains = 3;
custom_mcmc_options.n_steps = 20000;
custom_mcmc_options.burnin = 5000;
custom_mcmc_options.proposal_fraction = 0.02;
```

After running MCMC, inspect:

```matlab
interpret_mcmc_results(MCMC_results,true)
plot_mcmc_diagnostics(MCMC_results)
```

Important diagnostics include:

- acceptance rate by chain;
- final proposal scale by chain;
- split R-hat;
- effective sample size;
- trace plots;
- posterior histograms;
- whether samples are piling up against parameter bounds.

Short screening runs are not sufficient for publication inference.

### 5.3 Imported IceSurface ensemble weighting

Imported ice-surface histories are fixed, discrete histories rather than continuous MCMC parameters. Use:

```matlab
Model_icesurface_imported_ensemble_weights
```

This workflow:

1. evaluates each imported history;
2. calculates a log-likelihood;
3. converts likelihoods into posterior weights;
4. ranks the ensemble members;
5. plots weighted histories and likelihood/weight diagnostics.

If one history receives almost all posterior weight, that can be scientifically meaningful. It usually means the likelihood differences among histories are large relative to the stated measurement uncertainties and model assumptions.

---

## 6. Example input data

### 6.1 Measured cosmogenic-nuclide spreadsheets

Example files:

```text
Measured_datasets/exampleCoreData_101426.xlsx
Measured_datasets/exampleTransectData_101426.xlsx
```

The input spreadsheet uses one row per rock sample or measurement group. Required metadata include:

| Field | Description |
|---|---|
| Sample name | Text sample identifier. |
| Latitude | Decimal degrees. |
| Longitude | Decimal degrees. |
| Elevation | m above sea level, or the relevant elevation datum. |
| Atmospheric pressure | hPa; use `0` if unknown. |
| Position | Relative position, elevation along transect, or height relative to ice. |
| Thickness | Sample thickness, cm. |
| Density | Bulk density, g cm^-3. |
| Shielding | Topographic/snow/other shielding factor, unitless. |
| Top depth | cm below surface. |
| Bottom depth | cm below surface. |
| Collection year | Calendar year. |

Nuclide blocks are provided for 10Be, 14C and 26Al. Missing nuclides should be entered as `NaN` or omitted where supported. Each measured nuclide block can contain:

- concentration, atoms g^-1;
- 1-sigma concentration uncertainty, atoms g^-1;
- final mineral weight, g;
- optional exposure age and age uncertainties.

The model supports arbitrary combinations of 10Be, 14C and 26Al. Samples do not need to have all three nuclides.

### 6.2 Core data

Core/depth-profile models use sample depth information from the spreadsheet:

```text
top depth, bottom depth, thickness and density
```

Depths are entered in cm. The model converts to the internal mass-depth framework required by the forward model.

### 6.3 Transect data

Transect/surface models use the spreadsheet `position` column.

For the current vertical/elevation-transect implementation, `position` should represent either:

- sample elevation, in metres; or
- sample height relative to a shared datum, such as the modern ice surface.

For IceSurface and OneStage linear-thinning modes, cover depth depends on the difference between the modelled ice-surface elevation and this position/elevation value. Datum consistency is essential.

### 6.4 Time-series drivers

Time-series drivers are stored as `.mat` files in `Timeseries_datasets/`. Each driver must contain a `time_series` structure as described in Section 3.3.

To create a new driver, edit and run:

```matlab
Import_timeseries
```

Input files should contain two numeric columns:

```text
column 1 = time before present, years BP
column 2 = driver value
```

### 6.5 Imported IceSurface histories

Imported ice-surface histories can be created with:

```matlab
Import_ice_surface_history
```

Supported input styles are:

| Input mode | Description |
|---|---|
| `single_file` | One file containing `[time yr BP, ice surface m]`. |
| `column_ensemble` | One file containing `[time yr BP, member1, member2, ...]`. |
| `folder_ensemble` | A folder containing multiple files, each with `[time yr BP, ice surface m]`. |

The ice-surface elevation must use the same vertical datum as the sample elevations/positions.

---

## 7. Important units and conventions

| Quantity | User-facing unit/convention |
|---|---|
| Time bounds and durations | ka before present. |
| Time-series and imported-history files | years before present. |
| Model interval | years; normally `10`, `100`, or `1000`. |
| Sample depth | cm below surface. |
| Density | g cm^-3. |
| Ice/snow/rock cover depth | m. |
| Ice-surface elevation | m in the selected datum. |
| Erosion-rate bounds | mm ka^-1. |
| Concentrations | atoms g^-1. |
| Concentration uncertainties | 1 sigma, atoms g^-1. |

Internally, the forward model converts units as required. Users should keep the front-end scripts in the units shown above unless modifying the core functions deliberately.

---

## 8. Scaling models and production rates

Most front-end scripts use user-facing scaling-model names such as:

```matlab
scaling_model = 'LSDn';
```

Common choices include:

```matlab
'LSD'
'LSDn'
'Lm'
'St'
```

Some lower-level CRONUScalc functions use internal names such as `SF`, `SA` and `LM`. The front-end scripts handle the required translation where implemented.

Production-rate overrides can be supplied using:

```matlab
production_rates = [];
```

or a structure such as:

```matlab
production_rates.PsBe = 4.09;
production_rates.PsC  = 12.1;
production_rates.PsAl = 28.5;
production_rates.source = 'description of calibration or source';
```

Leave `production_rates = []` to use the bundled defaults.

---

## 9. Outputs

### 9.1 MC outputs

MC scripts return a structure named `MC_results` and can save compact `.mat` files to `Results/`.

Typical contents include:

- model family and data type;
- measured-data structures;
- sampled scenario parameters;
- predicted nuclide concentrations;
- misfit and likelihood information;
- formal fit/acceptance fields;
- scenario histories and diagnostics where applicable.

Plotting functions generate measured-versus-predicted concentration figures, consistency plots, exposure/burial plots, time-series plots, or ice-surface history figures depending on model family.

### 9.2 MCMC outputs

`Model_MCMC.m` returns and optionally saves `MCMC_results`.

Typical contents include:

- chain parameter arrays;
- log-prior, log-likelihood and log-posterior values;
- accepted/rejected move indicators;
- prediction structures;
- posterior parameter summaries;
- derived summaries for IceSurface, TimeSeries and DynamicPeriods models where available;
- diagnostics including split R-hat and approximate ESS.

Use:

```matlab
interpret_mcmc_results(MCMC_results,true)
```

to print practical guidance.

### 9.3 Imported ensemble outputs

`Model_icesurface_imported_ensemble_weights.m` returns `ensemble_results`, including:

- one likelihood per imported history;
- posterior weights;
- ranked member table;
- weighted derived summaries;
- weighted history plots.

---

## 10. Recommended modelling workflow

A robust modelling workflow is:

1. **Prepare measured data**
   - Check sample names, coordinates, depths, densities, shielding, collection year and nuclide concentrations.
   - Confirm missing nuclides are entered as `NaN` or omitted where supported.

2. **Choose a model family**
   - Use OneStage for simple exposure/burial hypotheses.
   - Use IceSurface for explicit ice-surface histories.
   - Use TimeSeries for thresholded climate or ice-volume drivers.
   - Use DynamicPeriods for prescribed repeated exposure/burial windows.

3. **Run MC screening first**
   - Start with broad but physically reasonable bounds.
   - Check whether any scenarios can fit the data.
   - Refine bounds only for scientific reasons.

4. **Inspect MC outputs**
   - Check predicted versus measured concentrations.
   - Check accepted scenarios and histories.
   - Check whether the inferred histories are physically plausible.

5. **Run MCMC follow-up**
   - Select the matching `mcmc_example` in `Model_MCMC.m`.
   - Use `mcmc_run_preset = 'screening'` first.
   - Adjust proposal settings and bounds if diagnostics are poor.
   - Use longer chains for final inference.

6. **Diagnose posterior quality**
   - Inspect traces, posterior histograms, R-hat and ESS.
   - Watch for low acceptance, poor mixing or posterior mass at prior bounds.
   - Compare posterior summaries with MC-screening behaviour.

7. **Report scientifically meaningful quantities**
   - For IceSurface: minimum ice-surface elevation, timing of lowstand, lowstand duration and sample exposure/burial durations.
   - For TimeSeries: threshold, start time, exposure duration and burial duration.
   - For DynamicPeriods: start time, period duration, exposure duration and burial duration.
   - For OneStage: start time, final duration, cover/ice-surface parameters and erosion/inheritance if sampled.

---

## 11. Common troubleshooting

### Matlab cannot find a function

Run the front-end script from the model-suite root folder and check:

```matlab
addpath(genpath(pwd))
which run_mcmc -all
which get_data_101426 -all
```

If these do not point inside the current model suite, reset the Matlab path or change the current folder to the suite root.

### Input spreadsheet not found

Check that the file exists and that the script uses the filename without `.xlsx`, for example:

```matlab
input_name = 'exampleCoreData_101426';
```

If required, use a relative path without the extension:

```matlab
input_name = fullfile('Measured_datasets','myCoreData');
```

### `Prodz called for depth greater than maxdepth`

Increase:

```matlab
prod_max_depth = 1000;
```

in the front-end script. This is most likely for deep-cover or high-erosion scenarios.

### Time-series import fails

Check that the input has two numeric columns:

```text
time yr BP, value
```

and no duplicate time points.

### MCMC acceptance is too low

Try:

```matlab
custom_mcmc_options.proposal_fraction = 0.02;
```

or narrower, scientifically justified parameter bounds. Also check whether the model family can fit the data at all using MC screening.

### MCMC acceptance is too high

Proposal steps may be too small. Increase `proposal_fraction` or parameter-specific proposal widths.

### R-hat is high or ESS is low

Run longer chains, improve proposal tuning, inspect trace plots, and check whether the posterior is multimodal or bounded by prior limits.

### Imported ensemble has one history with all posterior weight

This can be correct if likelihood differences are large. Check measurement uncertainties, selected nuclides, model assumptions and whether all histories use the correct datum.
