# Cell type colour definitions matching the reference analysis.
# Sources:
#   Zylberberg2025_H_HC/scripts/paper_plotting_scripts/colour_map.py
#   Zylberberg2025_H_HC/scripts/paper_plotting_scripts/colour_map_distal.py

import matplotlib.colors as mcolors

CELL_TYPE_COLOURS = {
    # Broad cell types (D7+5 and D7+11)
    "NPC":         (0.784, 0.012, 0.114),  # same hue as NPC1
    "NPC1":        (0.784, 0.012, 0.114),
    "NPC2":        (1, 0.502, 0),
    "RV/CSB":      (0.502, 0.827, 1),
    "PTA":         (0.376, 0.082, 0.604),
    "EN":          (0.502, 0.749, 0.502),
    "ED":          (0.502, 0.749, 0.502),
    "Endo":        (0, 1, 0.502),
    "EPod":        (1, 0.004, 1),
    "EPT":         (0.502, 0.827, 1),
    "EDT":         (1, 0.502, 0),
    "DT":          (0.376, 0.082, 0.604),
    "Stroma":      (0.984, 0.51, 0.8),
    "NC":          (0, 1, 1),
    "Unassigned1": (1, 1, 0),
    "Unassigned2": (0, 0, 1),
    "Distal RV":   (0, 0, 1),
    "LOH":         (0.998, 0.197, 0.495),

    # Distal subtypes (cell_type_distal = "Cluster N")
    # Colours from colour_map_distal.py; cluster assignments from NAMED_TO_CLUSTER:
    #   Cluster 1 = LOH/Macula Densa, Cluster 2 = TAL, Cluster 3 = TAL/DCT,
    #   Cluster 4 = DT,               Cluster 5 = Late DT, Cluster 6 = CNT
    "Cluster 1":   (0.776, 0.004, 0.102),  # LOH/Macula Densa
    "Cluster 2":   (1.0,   0.0,   1.0),    # TAL
    "Cluster 3":   (0.267, 0.557, 0.592),  # TAL/DCT
    "Cluster 4":   (0.502, 0.0,   0.773),  # DT
    "Cluster 5":   (0.443, 0.98,  0.914),  # Late DT
    "Cluster 6":   (0.275, 1.0,   0.133),  # CNT
}


def get_hex(cell_type: str, fallback: str = "#d3d3d3") -> str:
    """Return the hex colour for a cell type, or fallback if not in the map."""
    raw = CELL_TYPE_COLOURS.get(cell_type)
    if raw is None:
        return fallback
    try:
        return mcolors.to_hex(raw)
    except (ValueError, TypeError):
        return fallback


def apply_colormap(adata, obs_key: str) -> None:
    """
    Set adata.uns['{obs_key}_colors'] from CELL_TYPE_COLOURS.
    Unknown categories fall back to light grey.
    Must be called after obs[obs_key] has been set as a Categorical.
    """
    cats = list(adata.obs[obs_key].cat.categories)
    adata.uns[f"{obs_key}_colors"] = [get_hex(c) for c in cats]
