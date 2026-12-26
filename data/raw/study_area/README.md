# Study area: Harz National Park zoning (Gebietsgliederung)

Folder `Harz_Gebietsgliederung/` contains the files **exactly as downloaded** (`Harz_Gebietsgliederung.zip`), unchanged:

| Files | Content |
|---|---|
| `Naturbereiche_NI.*` | Lower Saxony part of Harz National Park, zones (`Zone` field) |
| `Naturbereiche_SAH.*` | Saxony-Anhalt part of Harz National Park, zones (`Zone` field) |
| `*.lyr`, `*.shp.xml`, `Datenlizenz Deutschland.pdf` | layer styles, metadata and the licence text supplied with the download |

Zones: Naturdynamikzone, Naturentwicklungszone, Nutzungszone, Talsperren und Teiche.

**Source:** Niedersächsisches Ministerium für Umwelt, Energie und Klimaschutz, via the NUMIS data and services catalogue:
https://numis.niedersachsen.de/trefferanzeige?docuuid=A85B671C-1783-4C1F-8B62-BC892AA50EAA

**Licence:** Datenlizenz Deutschland – Namensnennung. The catalogue page lists version 2.0 (dl-de/by-2-0, https://www.govdata.de/dl-de/by-2-0); the licence file in the download is version 1.0. Both allow use and redistribution with attribution.

**Attribution (Quellenvermerk):** Gebietsgliederung Nationalpark Harz (Naturbereiche_NI, Naturbereiche_SAH), Niedersächsisches Ministerium für Umwelt, Energie und Klimaschutz, NUMIS, dl-de/by-2-0.

**Coordinate system:** ETRS89 / UTM zone 32N with zone prefix ("8stellen", false easting 32 500 000; EPSG:4647 equivalent).
- The Python scripts reproject the files to EPSG:25832 on the fly (`geopandas.to_crs(25832)`); the files here are not modified.
- For Google Earth Engine, reproject both shapefiles to EPSG:25832 first (e.g. in QGIS: Export → Save Features As, CRS EPSG:25832) and upload them as table assets. **Change note (Veränderungshinweis)** for those GEE copies: reprojected to EPSG:25832; content unchanged.
