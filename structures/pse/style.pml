# --- Setup Appearance ---
bg_color white
set depth_cue, 1
set fog, 0.5

# --- 1. Cases & Controls ---
show spheres, cases
show spheres, controls
color red, cases
color blue, controls

# --- 2. Highlight Residue 256 for HDAC5 ---
create sphere_center, (resi 256)
show spheres, sphere_center
alter sphere_center, vdw = 15.0
rebuild
color orange, sphere_center
set sphere_transparency, 0.4, sphere_center

# --- 4. Secondary Structures ---
color marine, ss h
color yellow, ss s
color gray85, ss l+''

# Center view on the sphere
zoom sphere_center, 25