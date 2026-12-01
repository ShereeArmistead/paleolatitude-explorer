# Paleolatitude Explorer

**Live page: https://shereearmistead.github.io/paleolatitude-explorer/**

Put any present-day location back where it sat at any age up to 1800 million years ago, using published plate reconstructions. Type a latitude and longitude or click the map, move through time with the slider or type an age, and read the palaeolatitude, or follow it through time on the chart. Everything runs in your browser; locations you enter are not sent anywhere.

## Reconstructions

| Model | Ages | Reference |
|---|---|---|
| Merdith et al. (2021) | 0–1000 Ma | Earth-Science Reviews 214, 103477. doi:10.1016/j.earscirev.2020.103477 |
| Cao et al. (2024) | 0–1800 Ma | Geoscience Frontiers 15, 101922. doi:10.1016/j.gsf.2024.101922 (follows Merdith et al. 2021 before 1000 Ma) |
| Scotese (2008), PALEOMAP | 0–1100 Ma | PALEOMAP rotation model, as distributed with Cao, W. et al. (2018) supplementary material, Earth and Planetary Science Letters |

The plate models are the published work of their authors; please cite them if you use positions from this page.

## How far to trust the numbers

- Palaeolatitude comes from palaeomagnetism and is the best-constrained part.
- Palaeolongitude is not measured by palaeomagnetism; each model sets it by its own choices, so treat it as indicative only.
- Before about 540 Ma the models rest on far fewer palaeomagnetic poles and can disagree by tens of degrees; compare the models on the chart.

## How it works

Each location is assigned to the plate it sits on today (the model's static polygons) and rotated with that model's rotation file, using the same calculation as GPlates. The page's results were checked against pygplates at 3000 random plates, ages and locations for each model and agree exactly. Plate boundaries are each model's resolved topologies, saved every 5 million years.

`build/build_data.py` regenerates the files in `data/` from the published models (needs pygplates and gprm).

Made by Sheree Armistead, University of Tasmania.
