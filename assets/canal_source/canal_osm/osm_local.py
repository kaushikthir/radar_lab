"""OSM around the canal in the canal package frame (x east, y north, m; origin dam west end)."""
import json, csv, numpy as np
LAT0, LON0 = 1.415842, 103.914207
K = 111320.0
def xy(lat, lon): return ((lon - LON0) * K * np.cos(np.radians(LAT0)), (lat - LAT0) * 110574.0)
d = json.load(open('osm_canal.json'))
nodes = {e['id']: xy(e['lat'], e['lon']) for e in d['elements'] if e['type'] == 'node'}
ways = [e for e in d['elements'] if e['type'] == 'way' and 'tags' in e]
def coords(w): return np.array([nodes[n] for n in w['nodes'] if n in nodes])
def near(c, x0=-250, x1=600, y0=-850, y1=150):
    return len(c) and (c[:, 0].max() > x0) and (c[:, 0].min() < x1) and (c[:, 1].max() > y0) and (c[:, 1].min() < y1)
