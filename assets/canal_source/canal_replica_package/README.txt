Canal 1:1 replica package (Serangoon Reservoir arm, SIT Punggol / Coney Island)
Units: metres. Origin (0,0) = west end of dam face = 1.415842 N, 103.914207 E.
2D files: X = east, Y = north.  OBJ files: X = east, Y = up, Z = -north.
Source imagery: Google Earth 2D, 23 Mar 2026.

Layers
- canal_bank      : full canal outline to the bank line (under tree canopy)
- canopy_edge     : visible water edge / where tree canopy starts
- canopy_overhang : tree canopy patches over the water (flat; raise to tree height)
- platform        : round deck (dia 7.5 m) + walkway (1.9 m wide), separate layer

Files
- canal_plan.png / .svg          dimensioned plan + section table + platform detail
- canal_plan.dxf                 CAD, layers CANAL_BANK, CANOPY_EDGE, CANOPY_OVERHANG, PLATFORM, CENTRELINE, SECTIONS, TEXT
- canal_3d_layers.obj            canal_water, canopy_overhang_*, platform objects
- platform.obj                   platform only (deck height 0.5 m placeholder)
- canal_cross_sections.csv       sections every 25 m: canal width, open-water width, bank coords (local + lat/lon)
- outline_points.csv             all outline vertices by layer (local + lat/lon)
- canal_layers.kml / .geojson    same layers in lat/lon (open in Google Earth / GIS)
- canal_trace_on_imagery.jpg     verification overlay on satellite imagery
- platform_on_imagery.jpg        platform verification overlay

Accuracy: west wall +/-1-3 m; east bank under canopy +/-3-6 m; platform +/-0.3 m.
Depths, bank heights and deck height are not measurable from imagery.
