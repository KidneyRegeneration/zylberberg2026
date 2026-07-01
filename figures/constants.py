# Shared constants for all figure scripts.
# Import from here rather than redefining in each script.

# ─── Sample display names and canonical ordering ──────────────────────────────

# Maps the raw suffix (after stripping the D7_{n}_ prefix) to the display label.
SAMPLE_RENAME = {
    "F9H":       "FGF9_WNTOFF",
    "F10H":      "FGF10_WNTOFF",
    "F8bH":      "FGF8b_WNTOFF",
    "F9HC":      "FGF9_WNTON",
    "F10HC":     "FGF10_WNTON",
    "F8bHC":     "FGF8b_WNTON",
    "F10_F8bHC": "FGF10+8B_WNTON",
}

SAMPLE_ORDER = [
    "FGF9_WNTOFF",
    "FGF10_WNTOFF",
    "FGF8b_WNTOFF",
    "FGF9_WNTON",
    "FGF10_WNTON",
    "FGF8b_WNTON",
    "FGF10+8B_WNTON",
]

# ─── Cell type display ordering ───────────────────────────────────────────────

CELL_TYPE_ORDER = [
    "NPC", "NPC1", "NPC2", "PTA", "RV/CSB", "Distal RV",
    "EN", "ED", "EPod", "EPT", "EDT", "LOH",
    "DT", "NC", "Stroma", "Endo",
    "Unassigned1", "Unassigned2",
]

DISTAL_CLUSTER_ORDER = [
    "Cluster 1", "Cluster 2", "Cluster 3",
    "Cluster 4", "Cluster 5", "Cluster 6",
]

# Remaps named distal subtypes (as stored in the reference CSV) to the
# canonical "Cluster N" labels used throughout the figures.  Fully processed
# h5ads from the pipeline already have Cluster N values; this mapping is
# applied defensively so the figure scripts work correctly either way.
NAMED_TO_CLUSTER = {
    "LOH/Macula Densa": "Cluster 1",
    "TAL":              "Cluster 2",
    "TAL/DCT":          "Cluster 3",
    "DT":               "Cluster 4",
    "Late DT":          "Cluster 5",
    "CNT":              "Cluster 6",
}
