# Reproducing PC-90407

The main submission is at archive root. Each control directory contains a complete alternative table and the same manifest. The three files named official*.txt are local stdout from the unmodified level-0 checker. The name designates the program used. No official review has taken place.

Use [the task at its pinned commit](https://github.com/yuema137/physics-commons-tasks/tree/ae94c10dc7fb00dfa3ee96d81c198573688e2740/tasks/cms-dimuon-resolution) and its pinned skim. The data are from the CMS Collaboration, [Run2016G DoubleMuon](https://doi.org/10.7483/OPENDATA.CMS.ZQS3.LGLP) and [the legacy validation list](https://opendata.cern.ch/record/14220). This independent work uses CMS open data. It has no CMS or CERN endorsement.

The local run used CPython 3.14.7, one computational thread and the distributions in requirements.lock. The files in the archive require no network given those packages, the pinned sources and the skim. From this extracted directory, set TASK to the absolute directory containing the official check.py, SKIM to the absolute path of the official skim and DATA to the location of the complete manifest files if needed.

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1
# Optional if starting with nine full ROOT files and the validated-runs JSON
python3 -I serial_skim.py "$TASK" "$DATA" "$SKIM"
# Rebuild from a pinned skim
python3 -I train.py "$TASK" "$SKIM" replay --controls
cmp corrections.json replay/corrections.json
cmp training_manifest.json replay/training_manifest.json
cmp control0/corrections.json replay/control0.json
cmp control1/corrections.json replay/control1.json
python3 -I "$TASK/check.py" . --skim "$SKIM" --n-boot 100
python3 -I "$TASK/check.py" control0 --skim "$SKIM" --n-boot 100
python3 -I "$TASK/check.py" control1 --skim "$SKIM" --n-boot 100
python3 -I audit.py "$TASK" "$SKIM" replay regenerated.json
python3 -I extend.py "$TASK" "$SKIM" replay regenerated.json regenerated_extended.json
```

The training command reads only the designated training rows for fitting. The run column selects those rows. Only train and validation IDs enter the manifest. Numeric last bits may depend on the scientific stack. The controls use the same first three tables. The gain-zero version has a constant final 1.0002 curvature factor. Training uses no random seed. The paired bootstrap uses 20261218. Reproduction by an independent evaluator requires a separate audited run.

The optional full-file adapter checks SHA-256 and Adler-32 on complete inputs. The reported local experiment instead retrieved the relevant byte ranges and verified the complete sorted skim digest. The adapter invokes the same reference selection and is supplied for convenience. The evidence JSON contains fitted parameters, histograms and bootstrap widths. The extended run adds draws 101 to 500 for the main result, the gain-zero control and the pilot.
