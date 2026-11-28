# Gating-tree templates

A template is the *structure* of a gating tree; the gate positions are set per experiment in the app (tab 2 →
Gating tree) and saved in `<experiment>/_gating/state.rds`. Build or edit a tree in the app and **Save tree as
template** to add one here. The app offers every template whose axes are all in the experiment's panel.

| column | meaning |
|---|---|
| population | unique name |
| parent | `Live` (after debris / singlet / live gates) or an earlier population (parents must come first) |
| x, y | axes of the 2-D plot the gate is drawn on: any panel marker (as named in `_AutoSpectral_QC/fcs_control_file.csv`) or `FSC-A`, `FSC-H`, `SSC-A`, `SSC-H` |
| xgate, ygate | `+`, `-` or empty (any) — which side of the suggested cut the rectangle starts on |
| method | how the suggested cut is found: `tallest` (valley below the tallest positive peak, default), `first` (first valley above the negative peak; CD45 keeps CD45-dim granulocytes), `last` (valley just below the brightest peak; CD14 monocytes above CD14-dim granulocytes) |

Each population is a rectangle the user can drag and resize; an edge dragged to the plot border is unbounded.
Populations with the same parent, axis and method share the suggested cut, so e.g. CD4T / CD8T / DNT / DPT start
as aligned quadrants. Markers that shift rather than split (EGFR, activation markers, cytokines after PMA) are read
out from `mfi.csv`, not gated.
