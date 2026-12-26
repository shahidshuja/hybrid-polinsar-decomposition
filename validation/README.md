# Urban area validation

segmentation_validation.py compares the urban area found by each decomposition (FRE3, Y4O,
BF4, i6SD and the hybrid) with a high-resolution basemap. The basemap and the models are
segmented with fixed rules, and the basemap is not used to tune the models.

## Method

1. Basemap: SLIC segments of about 50 m on the RGB image at zoom 16 (about 2 m pixels).
   k-means puts them into 4 groups using greenness, texture and brightness. The group with
   the most texture (roofs and streets) is urban. The result is put on a 10 m grid.
2. Models: Pd, Pv and Ps are averaged on the same grid and divided by the total power. SLIC
   segments of about 50 m are put into 2 groups with k-means. The group with the lower
   volume share is urban.
3. The two maps are compared over the whole area and in four 2 km tiles.

| Setting | Basemap | Models |
|---|---|---|
| Segment size | 50 m | 50 m |
| SLIC compactness | 10 | 0.3 |
| k-means groups | 4 | 2 |
| Features | excess green, 5x5 texture, brightness | shares Pd, Pv, Ps |

## Basemap

The basemap is Bing Aerial (Microsoft), exported from QGIS. It is not included here because
the Bing Maps terms do not allow it to be redistributed.

- Area: 77.9898 to 78.0405 E, 30.3071 to 30.3506 N (Dehradun, about 4.9 x 4.8 km)
- Zoom: 16
- QGIS: add the imagery as an XYZ layer, then Processing Toolbox > Raster tools >
  Generate XYZ tiles (MBTiles), with the area above, minimum and maximum zoom 16 and PNG tiles

Check that the terms of your imagery provider allow this export. Bing updates its images, so
a new export can give slightly different numbers.

## Model maps

One GeoTIFF per sensor and model, named SENSOR_MODEL.tif (for example RS2_Hybrid.tif), in
EPSG:4326 with linear powers. The band descriptions start with Pd, Pv and Ps. Other bands,
such as helix, count towards the total power. The maps of the full scenes are not included
because the SAR data are licensed.

The TSX maps were shifted by -0.002806 degrees in latitude and +0.000764 degrees in longitude
to match the ground position of a known building.

## Run

    pip install -r requirements.txt
    python segmentation_validation.py --mbtiles basemap.mbtiles --gtiff maps --sensors TSX:_corrected RS2: ALOS: --lat 30.33 --pixel 2.06

The text after the colon is added to the file name, here TSX_Hybrid_corrected.tif. Use
--seg 100 --k 3 for the second setting in the results. --lat and --pixel are the values used
for the results below. Leave them out for another area or zoom, and they are worked out from
the basemap.

## Results

IoU with the basemap, and the area error in brackets:

| Sensor | FRE3 | Y4O | BF4 | i6SD | Hybrid |
|---|---|---|---|---|---|
| TSX | 24% (−44%) | 24% (−34%) | 25% (−29%) | 38% (−50%) | 58% (−15%) |
| RS2 | 36% (−30%) | 31% (−65%) | 43% (−50%) | 59% (−25%) | 63% (−4%) |
| ALOS | 29% (−37%) | 36% (−18%) | 42% (−1%) | 30% (−41%) | 71% (+15%) |

All scores are in [results.md](results.md).

- The segmented basemap is taken as the reference.
- The segmentation is sensitive to the grid position. Moving the cell edges by a few
  centimetres changed the IoU by up to about 1 point with 50 m segments and 3 points with
  100 m segments. The ranking of the models did not change.
- The rule for the models looks for low volume power, which is what the hybrid is made to
  give over buildings. Other rules can rank the models differently.
- The area is small, and all three scenes are from one city.
