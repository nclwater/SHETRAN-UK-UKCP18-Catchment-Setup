"""
-----------------------------------------------------------------------------
Bias Correct the UKCP18 Climate Data Using Monthly Means
Ben Smith (adapted from David Prichard)
05/06/2023
-----------------------------------------------------------------------------

This is the updated method from:
"SHETRAN_GB_2021/01_Scripts/SHETRAN_UK_APM_UKCP18/2_bias_correction_quantile_mapping - INCORRECT_30yr_period_method.py"
This script applies the same method, but across each month instead of the periods as wholes.

The Eflag method that takes into account the monthly means can be found here:
https://essd.copernicus.org/preprints/essd-2022-40/essd-2022-40.pdf

This script adapts the previously setup SHETRAN simulations to bias corrected climate data. This is slightly
different to the previous version on this script as it does not break down the scenarios into decades. Because of
this, in the function for bias correcting, we no longer use the Three distinct periods of Historical Control and
Future, but instead take the first period of the simulation that is equivalent to the historical period and use that
to replace the control. Essentially, we need a historical, an equivalent to compare it to, and then the data we are
editing. If you change this script then make sure that you edit that second argument in the bias correction function
to ensure that it matches the historical period!

The historical period is 01/01/1980 - 01/01/2011.
The 12kmUKCP18 period is 01/12/1980 - 01/12/2080.
A difference of 335 days and a length of 10988 from the start of the UKCP18 dataset, used later.
    from datetime import date
    diff = date(1980, 12, 1) - date(1980, 1, 1)
    print(diff.days)
    print((date(2011, 1, 1) - date(1980, 12, 1)).days)

I have also changed the folder naming so that it is bcmm_xx, rather than bc_xx.

This script checks what simulations have already been created via the log_bc.csv. Any that
already exist will not be reprocessed.

The log file is a bastard. If you want to recreate simulations, make sure that these aren't in
the log file as these will be skipped - you can just open this and delete some/all of it manually.

It is a bit weird that it runs through variables first, then catchments, but this works. Consider
changing to run through catchments, then variables.

TODO:
    - There is an issue with the log file - if you open this in Excel, it will change the RCP names
      to numbers, i.e. 05 --> 5. This will then mean that the logs will not match and you will overwrite
      the previous setups. There may be simple ways to change this using Pandas. I have added a botch to
      check these both as strings and numbers.

conda activate \ProgramData\Water_Blade_Programs\BenSmith\SHETRAN
I:
cd SHETRAN_GB_2021\01_Scripts\SHETRAN_UK_Autocal_UKCP18_UDMbaseline
python 01b_Bias_Correction_Quantile_Mapping_Monthly_Means.py REM 15 15
-----------------------------------------------------------------------------
"""

import os
import shutil
import numpy as np
import pandas as pd
from scipy.stats.mstats import mquantiles
from scipy.interpolate import interp1d
# from zipfile import ZipFile, ZIP_DEFLATED

# -----------------------------------------------------------------------------

root = 'I:/SHETRAN_GB_2021/'
historical_folder = root + '04_Historical_Simulations/SHETRAN_UK_AMP_Historical/'
scenario_folder = root + '05_Climate_Change_Simulations/01_UKCP18_APM/Non Bias Corrected Simulations/'
simulation_list = root + '01_Scripts/SHETRAN_UK_Autocal_UKCP18_UDMbaseline/Catchments_for_Bias_Control_Script.csv'
bias_corrected_folder = root + '05_Climate_Change_Simulations/00_UKCP18_CATCHMENT_CLIMATE_FILES_MonthlyMeans/'

log_path = bias_corrected_folder + 'bc_log.csv'
log_append = True  # Not fully sure the purpose of the code linked to this, but it is best as True

RCMs = ["01", '04', "05", '06', '07', '08', '09', '10', '11', '12', '13', '15']

variables = ['Precip', 'PET', 'Temp']  # This may crash without all three. 'Precip', 'PET', 'Temp'
variables_standard = {'Precip': 'pr', 'PET': 'pet', 'Temp': 'tas'}

use_multiprocessing = True  # True/False
nprocs = 30  # /32 Does not seem to work when set to 1.


# -----------------------------------------------------------------------------
# Add a list for tracking missing data - this will print files that have missing historical data
# as this will cause errors in the output bias corrected data.
track_missing_data = []


def read_ascii_raster(file_path, data_type=int, return_metadata=True):
    """Read ascii raster into numpy array, optionally returning headers."""
    headers = []
    dc = {}
    with open(file_path, 'r') as fh:
        for i in range(6):
            line = fh.readline()
            headers.append(line.rstrip())
            key, val = line.rstrip().split()
            dc[key.lower()] = val
    ncols = int(dc['ncols'])
    nrows = int(dc['nrows'])
    xll = float(dc['xllcorner'])
    yll = float(dc['yllcorner'])
    cellsize = float(dc['cellsize'])
    nodata = float(dc['nodata_value'])  # Changed from NODATA_value

    arr = np.loadtxt(file_path, dtype=data_type, skiprows=6)

    headers = '\n'.join(headers)
    headers = headers.rstrip()

    if return_metadata:
        return arr, ncols, nrows, xll, yll, cellsize, headers
    else:
        return arr


def eqm(obs, baseline, UCKPfull, nbins=1000, extrapolate=None):
    """Empirical quantile mapping.

    Based on:
    https://svn.oss.deltares.nl/repos/openearthtools/trunk/python/applications/hydrotools/hydrotools/statistics/bias_correction.py

    Args:
        obs: observed climate data for the training period
        baseline: simulated climate by the model for the same variable obs for the training ("control") period
        UCKPfull: simulated climate for the variables used in baseline, but considering the test/projection ("scenario") period
        nbins: number of quantile bins
        extrapolate: None or 'constant', indicating the extrapolation method to be applied to correct values in
                     'UCKPfull' that are out of the range of lowest and highest quantile of 'baseline'
    """

    binmid = np.arange((1. / nbins) * 0.5, 1., 1. / nbins)

    qo = mquantiles(obs[np.isfinite(obs)], prob=binmid)
    qp = mquantiles(baseline[np.isfinite(baseline)], prob=binmid)

    p2o = interp1d(qp, qo, kind='linear', bounds_error=False)

    c = p2o(UCKPfull)

    if extrapolate is None:
        c[UCKPfull > np.max(qp)] = qo[-1]
        c[UCKPfull < np.min(qp)] = qo[0]
    elif extrapolate == 'constant':
        c[UCKPfull > np.max(qp)] = UCKPfull[UCKPfull > np.max(qp)] + qo[-1] - qp[-1]
        c[UCKPfull < np.min(qp)] = UCKPfull[UCKPfull < np.min(qp)] + qo[0] - qp[0]

    return c


def process_catchment(hist_folder, dest_folder, cat, model, variable):  # , q=None

    print(model, variables_standard[variable], cat)

    # Set up a path to write to:
    destination_folder = dest_folder + "bcm_" + model + '/' + cat + "/"

    # # Check whether file exists already:
    # zip_file_path = f'{dest_folder}bcm_{model}/{cat}_climate_files.zip'

    # # Open the zipfile:
    # with ZipFile(zip_file_path, 'r', ZIP_DEFLATED) as zip_file:
    #     # Check whether the file exists:
    #     if f"{cat}_{variable}.csv" in [member.filename for member in zip_file.infolist()]:
    #         # If the zip data is already the right length (360000)
    #         if len(pd.read_csv(zip_file.open(f"{cat}_{variable}.csv"))) >= 36000:
    #             process_variable = False
    #         else:
    #             process_variable = True
    #     else:
    #         process_variable = True
    #
    # if process_variable:

    # Read catchment mask
    mask, ncols, nrows, xll, yll, cellsize, hdrs = read_ascii_raster(f"{hist_folder}{cat}/{cat}_Mask.asc",
                                                                     data_type=int, return_metadata=True)

    # Read historical and scenario cell ID files
    cells_historical = read_ascii_raster(f"{hist_folder}{cat}/{cat}_Cells.asc", return_metadata=False)
    cells_12km = read_ascii_raster(f"{scenario_folder}{model}/{cat}/{cat}_Cells.asc", return_metadata=False)

    # Read UKCP18 pre-correction time series file:
    raw_ukcp18 = pd.read_csv(f"{scenario_folder}{model}/{cat}/{cat}_{variable}.csv")

    # Read historical time series file
    historical_data = pd.read_csv(f"{hist_folder}{cat}/{cat}_{variable}.csv")
    historical_data.index = pd.date_range(start="01/01/1980", periods=len(historical_data))  # end="01/01/2011")

    # Check that the historical data does not contain missing values, in previous runs this created
    # insane values. If there are missing values then you should sort that...
    missing_values = historical_data.isnull().sum().sum()
    if missing_values > 0:
        print(f'ERROR: {cat} has {missing_values} missing values. Check validity of bias-correction & fill input data.')
        track_missing_data.append(f'{cat}_{model}_{variable}')
        with open(f"ERROR_{destination_folder}{cat}.txt", 'w') as f:
            f.write(f'{cat} {variable} is missing {missing_values} historical data values! '
                    f'This will cause extreme values in the with the bias correction calculations. '
                    f'Check the historical input data and fill any gaps.')

    # Remove all values <0.01:
    # > Reasoning being that these are not measurable by gauges and so are actually dry days.
    # > Having done a few tests I don't think this makes any difference, and may not be justified.
    # if variable == "Precip":
    #     historical_data[historical_data <= 0.01] = 0
    #     raw_ukcp18[raw_ukcp18 <= 0.01] = 0

    # --- Conduct cell-wise quantile mapping:

    month_indexes = np.arange(start=0, step=30, stop=360)
    year_indexes_baseline = np.arange(start=0, step=360, stop=(360 * 30))
    year_indexes_future = np.arange(start=0, step=360, stop=(360 * 100))

    # Generate an empty dataframe to hold the data:
    corr_series = pd.DataFrame(np.empty((36000, len(historical_data.columns))),
                               columns=np.arange(1, len(historical_data.columns)+1))

    # Run through the rows of the catchment map:
    for yi in range(nrows):
        # Run through the columns of the catchment map:
        for xi in range(ncols):
            # If the cell is in the domain then do the calculations
            if mask[yi, xi] == 0:
                historical_cell = str(cells_historical[yi, xi])
                UKCP18_cell = str(cells_12km[yi, xi])

                # raw_UKCP18_series = raw_ukcp18.loc[:, UKCP18_cell].values

                for month in range(12):

                    month_index = month_indexes[month]

                    months_baseline = np.concatenate([i + np.arange(0, 30) for i in year_indexes_baseline + month_index])
                    months_future = np.concatenate([i + np.arange(0, 30) for i in year_indexes_future + month_index])

                    corrected_series = eqm(obs=historical_data.loc[historical_data.index.month == ((month + 11) % 12 + 1), historical_cell].values,
                                           # ^^ Observed data for cell and months of interest.
                                           # ^^ UKCP18 starts in November, so I've added 10 to the months to get
                                           #    historical and UKCP18 data to start on the Novembers.
                                           baseline=raw_ukcp18.loc[months_baseline, UKCP18_cell].values,
                                           # ^^ Training on (01/11/1980-30/12/2010)
                                           UCKPfull=raw_ukcp18.loc[months_future, UKCP18_cell].values,
                                           # ^^ Whole UKCP18 period, just considering the relevant month each time.
                                           nbins=1000,  # Decreasing the bins will make a difference to results.
                                           extrapolate='constant')

                    # Make sure that we have not bias controlled any negative values:
                    if variable in ['Precip', 'PET']:
                        corrected_series[corrected_series < 0.0] = 0.0

                    corr_series.iloc[months_future, int(historical_cell) - 1] = corrected_series

    corr_series = corr_series.round(2)

    # Write the corrected dataset:
    pd.DataFrame(corr_series).to_csv(f"{destination_folder}{cat}_{variable}.csv", index=None)

    # Write the corrected dataset as a zipfile:
    # pd.DataFrame(corr_series).to_csv(zip_file_path, mode='a', index=None,
    #                                  compression=dict(method='zip', archive_name=f'{cat}_{variable}.csv'))

    # else:
    #     print(model, variables_standard[variable], cat, " - SKIPPED AS COMPLETE")

    # --- Copy pre-correction Cells file that does not need to be changed:
    if variable == 'Precip':
        # Cells map needs to come from historical, not pre-correction.
        shutil.copy(f"{historical_folder}{cat}/{cat}_Cells.asc", f"{destination_folder}{cat}_Cells.asc")
        # with ZipFile(zip_file_path, 'a', ZIP_DEFLATED) as zip_file:
        #     # Check whether the Cells file exists and write it if not:
        #     # if cat+"_Cells.asc" not in [member.filename for member in zip_file.infolist()]:
        #     zip_file.write(f"{historical_folder}{cat}/{cat}_Cells.asc", arcname=cat+"_Cells.asc")


def process_catchment_mp(hist_folder, dest_folder, catch, model, variable, q):
    try:
        process_catchment(hist_folder=hist_folder, dest_folder=dest_folder,
                          cat=catch, model=model, variable=variable)
        output_line = [model, variable, catch, 'Y']
    except Exception as e:
        print(e)
        output_line = [model, variable, catch, 'N']
    output_line = ','.join(output_line)
    q.put(output_line)


def log_status(log_path, q):
    with open(log_path, 'a') as fh:
        if not log_append:
            fh.write('Model,Variable,Catchment,Flag\n')
        while True:
            msg = q.get()
            if msg == 'kill':
                break
            fh.write(msg + '\n')
            fh.flush()


def process_mp(cases_to_processs):
    manager = mp.Manager()
    q = manager.Queue()
    pool = mp.Pool(nprocs)

    logger = pool.apply_async(log_status, (log_path, q))

    jobs = []

    for case in cases_to_process:
        rcm, variable, catch = case
        job = pool.apply_async(process_catchment_mp, (historical_folder, bias_corrected_folder,
                                                      catch, rcm, variable, q))
        jobs.append(job)

    for job in jobs:
        job.get()

    q.put('kill')
    pool.close()
    pool.join()


# -----------------------------------------------------------------------------

catchments = pd.read_csv(simulation_list)["Simulation_Name"]
# catchments = catchments[catchments <= 10000] (Use to crop list if required)
catchments = [str(c) for c in catchments]
# OR
# catchments = ["64001"]

# Make initial log file based on cases processed so far
# - THEN COMMENT OUT - not sure whether this actually works... maybe just make the log file manually (30 seconds)
## RCMs = ['01', '04', '05']
# with open(log_path, 'a') as fh_log:
#     fh_log.write('Model,Variable,Catchment,Flag\n')
#     # for scenario in scenarios:
#     for model in RCMs:
#         for variable in variables:
#             for catch in catchments:
#                 print(model, variable, catch)
#                 case_folder = scenario_folder + '/' + model + '_bc/' + catch + '/'
#                 series_path = case_folder + catch + '_' + variable + '.csv'
#                 if os.path.exists(series_path):
#                     flag = 'Y'
#                 else:
#                     flag = 'N'
#                 output_line = [model, variable, catch, flag]
#                 output_line = ','.join(output_line)
#                 fh_log.write(output_line + '\n')
# sys.exit()

processed = []
if log_append:
    with open(log_path, 'r') as fh_log:
        fh_log.readline()
        for line in fh_log:
            line = line.rstrip().split(',')
            ##case = line[:-1]
            case = line
            case = '_'.join(case)
            processed.append(case)

# TODO - Consider changing the read/write lines to Pandas.
# lg = pd.read_csv(log_path, dtype=str)
# lg = lg["Model"] + "_" + lg["Variable"] + "_" + lg["Catchment"] + "_" + lg["Flag"]

cases_to_process = []
for rcm in RCMs:

    # Create a Bias Controlled folder for each RCM to store the new simulations:
    rcp_output_folder = bias_corrected_folder + "bcm_" + rcm + '/'
    if not os.path.exists(rcp_output_folder):
        os.mkdir(rcp_output_folder)

    # Run through the variables and add them to a job list:
    for catch in catchments:

        # Create a catchment folder to store each new simulation:
        output_folder = rcp_output_folder + catch + "/"
        if not os.path.exists(output_folder):
            os.mkdir(output_folder)

        # Run through the variables and add them to a job list:
        for variable in variables:
            case_str = '_'.join([rcm, variable, catch, 'Y'])
            case_int = '_'.join([str(int(rcm)), variable, catch, 'Y'])
            if (case_str not in processed) and (case_int not in processed):
                cases_to_process.append([rcm, variable, catch])



if __name__ == "__main__":

    if use_multiprocessing:
        import multiprocessing as mp

        # print(f"Processing: {catchments}")

        process_mp(cases_to_process)
    else:
        with open(log_path, 'a') as fh_log:
            if not log_append:
                fh_log.write('Model,Variable,Catchment,Flag\n')

        for case in cases_to_process:
            rcm, variable, catchment = case

            try:
                process_catchment(hist_folder=historical_folder, dest_folder=bias_corrected_folder,
                                  cat=catchment, model=rcm, variable=variable)
                # output_line = [rcm, variable, catch, 'Y']
                output_line = ','.join([rcm, variable, catchment, 'Y'])
                fh_log.write(output_line + '\n', )
            except Exception as e:
                print(e)
                output_line = [rcm, variable, catchment, 'N']
                output_line = ','.join(output_line)
                fh_log.write(output_line + '\n')

print(track_missing_data)

