# Seismic processing and AVO analysis, North Viking Graben

Real 2D marine data (Mobil AVO Line 12, North Sea) processed in Python from raw shot records to a time-migrated section. Eight versions of the processing are compared, tuned at one well and tested blind at a second, to see how far the amplitude-versus-offset (AVO) result depends on processing choices.

**[Read the full report (PDF)](10_Final_Report/Seismic_AVO_Project_Report.pdf)** or [as Markdown](10_Final_Report/report.md).

![Migrated section without and with interpretation](07_Figures_and_Visualisations/fig12_migration_interpretation.png)

## Main results

- **Multiple removal mattered most.** From the simplest to the full workflow, the correlation between real gathers and well-log synthetics rose from 0.14 to 0.43 at Well A (tuning) and from 0.29 to 0.49 at Well B (blind test).
- **Radon demultiple caused 87 % of the variation in AVO gradient** between workflows along a 12 km reflector near the Base Cretaceous.
- **All eight workflows agreed on the direction of the AVO trend at 61 %** of 971 locations.
- **The AVO gradient was not validated at the wells.** Its correlation with the prediction at Well B was close to zero, so no hydrocarbon claim is made from it.

![Correlation with well synthetics for each workflow](07_Figures_and_Visualisations/fig10_blind_validation.png)

## Method

Band-pass and zero-phase signature correction, spreading correction, velocity analysis, NMO, AVO fitting (5 to 30 degrees) and Kirchhoff prestack time migration are the same in every run. Three choices are switched on or off, giving 2 x 2 x 2 = 8 workflows: shot and channel balancing, predictive deconvolution, and parabolic Radon demultiple.

## Reproduce

Python 3.10 or newer, 8 GB memory, 12 GB free disk space. The two notebooks in `05_Notebooks` run without the raw data.

```
cd 04_Source_Code
pip install -r requirements.txt
python download_data.py            # 750 MB, checks the files
python test_synthetic.py           # code checks with known answers
python trace_rms.py
python velocity.py                 # velocity model
python tune_well_a.py              # Radon cut test, Well A only
python run_workflows.py 1 2 3 4 5 6 7 8
python run_workflows.py 8 v98      # velocity 2 % lower
python run_workflows.py 8 v102     # velocity 2 % higher
python run_workflows.py 1 8 m      # migrated versions (slowest step)
python validate_wells.py
python stability.py
python figures.py
```

Large intermediate files go to a `work` folder, which can be deleted at any time.

## Folders

| Folder | Contents |
|---|---|
| 01_Project_Proposal | Plan and changes made during the work |
| 02_Original_Dataset | Well files, source signature, checksums. The 750 MB raw SEG-Y file is not included; use `download_data.py` |
| 03_Processed_Dataset | Stacks and migrated section (SEG-Y), A and B sections, velocities |
| 04_Source_Code | All code |
| 05_Notebooks | Two notebooks |
| 06_Processing_Results | Well-tie gathers and AVO along the reflector |
| 07_Figures_and_Visualisations | All figures |
| 08_Interpretation | Tracked reflector, fault picks, interpreted section |
| 09_Validation | Well tests, tuning table, effect of each choice |
| 10_Final_Report | PDF report and its source |
| 11_References | References and data terms |

## Credits

Data: Mobil; Keys and Foster (1998), SEG Open File Publications No. 4. An AI assistant (Claude) wrote and ran the code and drafted the report.
