# What's new

## Highlights

- Ground plane openings are found in layouts exported by KLayout (1.10.1)
- Merged vias store their fill factor, for gds2palace's fill factor correction (1.10.0)
- Merged vias follow 45° metal edges: no staircase, no via face on the metal face (1.10.0)
- Holes in merged metal are kept (1.9.1)
- Layers with a datatype, for stackup format 3.2 (1.9.0)
- gdstk instead of gdspy: 3 to 15 times faster, no more hangs (1.8.0)
- Only density-fill cutouts are filled; clearances around circuits and pad openings stay (1.8.0)
- The design cell is found automatically, or chosen with `--cell` (1.7.1)
- Repeated openings in ground planes filled, one-off openings kept (1.7.0)

## 1.10.1 (10 December 2026)

### Fixes

**Ground plane openings are found in layouts exported by KLayout.**  
KLayout writes a metal mesh with its openings as one large polygon with zero-width cuts, and the cuts can join
separate parts of the plane. The measurement of ground plane openings (`fill_ground_holes` of `run_simplify`, and
`measure_holes` / `fill_ground_holes` of the gds2palace MCP) dropped such a polygon completely, so its openings were
neither reported nor filled. These polygons are now read the way a GDSII reader reads them (as gdstk's boolean does), and the openings are found.
Layouts whose ground planes are drawn as tiles or small pieces were not affected. A warning now says when the merged
metal of a layer differs from the drawn metal by more than 0.1 %, so that openings measured on it can't go missing
unnoticed again.

## 1.10.0 (7 December 2026)

### New

**The fill factor of merged vias is stored in the GDSII file.**  
A merged via is solid via metal over its whole area, so its conductance is too high by 1/fill factor, about 5 times
for a TopVia2 array. Before, the fill factor was lost: gds2palace's `fill_factor_correction` saw merged vias from
gds_prepare_for_EM as solid metal. Now each merged via polygon carries its fill factor (original via area / merged
area) as a GDS property, attribute 1 with the value `fill_factor=0.1770`, and the log prints it per layer. gds2palace
0.13.3 and newer and gds2openEMS newer than 0.8.1 use it with `settings['fill_factor_correction']`. Vias merged
before, with a stored fill factor, count with it when they are merged again, so a second run over a prepared file
keeps the values. The same via drawn twice (e.g. a cell placed twice) counts once. This affects `gds_prepare_for_EM`,
`gds_simplify`, setupEM's Simplify GDS and the gds2palace MCP server. Tools that don't know the property ignore it.

### Changed behaviour

**Merged vias follow 45° metal edges.**  
A via array under a metal edge that isn't parallel to the x or y axis (an octagon pad, an inductor's 45° corners) used
to give a merged via shape with a staircase outline. Its steps ended at many distances from the metal edge, some only
a few nm, and vias clipped at the metal overlap had faces exactly on the 45° metal face. Both make thin or flat mesh
elements. Now the steps are filled up to a line parallel to the metal edge, through the via corner closest to it,
wherever the via array runs along that edge over a few grid pitches. No via shape comes closer than 0.1 µm to such an
edge: closer parts are cut back. Along axis-parallel metal edges, via shapes stay as drawn, also with an enclosure
below 0.1 µm. Merged vias still never connect different metal shapes. This affects `gds_prepare_for_EM`,
`gds_simplify`, setupEM's Simplify GDS and the gds2palace MCP server. In the inductor test case, the via area changes
by +0.2 % (Via4) to −1.6 % (TopVia2, vias clipped at 45° edges); layouts without 45° metal edges are unchanged. In the
KLayout plug-in test layouts, at most 0.01 µm² per layer changed.

<img src="png/via_snap_before_after.png" width="800" alt="Merged vias at 45° metal edges, before and after" />

Top row: earlier versions, bottom row: now. Left: a via array under an octagon pad's 45° edge. Middle: vias that cross
a 45° edge (zoomed in). Right: an axis-parallel edge with 0.05 µm enclosure, unchanged.

**Step 5 merges metal layers only.**  
The per-layer merge no longer merges via layers again after via array merging. The via geometry is the same, but
shapes with holes no longer end up as many small polygons (TopVia1 of an inductor tape-out: 1,328 instead of 3,276).

## 1.9.1 (29 November 2026)

### Fixes

- Holes in merged metal are kept. When shapes were merged, a hole could come out filled, e.g. a cut-out of a Metal1
  plane around transistors. This affected `gds_prepare_for_EM`, `gds_simplify`, setupEM's Simplify GDS and the
  gds2palace MCP server. Layouts prepared with an earlier version may have such filled cut-outs.

## 1.9.0 (27 November 2026, released with 1.9.1)

### New

**Layers with a datatype.**  
A stackup layer that names its GDS datatype (gds2palace stackup format 3.2, e.g. a metal on 68/20 and a via on
68/44) is now simplified on that datatype only. This concerns setupEM's Simplify GDS and the gds2palace MCP server,
which take their layers from the stackup. Before, such layers were left out without a message. The command-line
tools work as before.

## 1.8.0 (19 November 2026)

### New

**gdstk instead of gdspy, 3 to 15 times faster.**  
Layouts where gdspy never finished (it could hang on some polygons with holes) now run in seconds. Large layouts
with millions of fill vias, such as a full chip with its pad frame, are also much faster. On long runs,
gds_prepare_for_EM shows its progress every 10 seconds and how long each step took.

### Changed behaviour

Results change in these places. Simulations of a layout prepared with 1.8 are not directly comparable with ones
prepared with 1.7.

- Merged vias are complete. Before, strips of up to about 2 µm were cut out of them, and rings of vias came out cut
  open. Merged via area goes up, typically by 0.5 to 10 %.
- Circuit blocks are no longer deleted as seal rings when their wiring is drawn as paths and only fill sits along
  their border.
- Holes are filled only if they are density-fill cutouts. Before, every hole was filled: a ground plane's clearance
  around a circuit became solid metal over the circuit, as did openings under pads and around inductors. Now a hole
  with a metal island inside, or a large one-off opening, is kept.
- Without a cell name, setupEM's Simplify GDS and the gds2palace MCP server take the design cell, like the
  command-line tools: the largest top-level cell, never KLayout's `$$$CONTEXT_INFO$$$`.
- `open_gds_cell()` in gds_simplify_for_em returns gdstk objects. Use setupEM and gds2palace_mcp versions that
  support this.

## 1.7.2 (12 November 2026)

### Fixes

- A metal strip reaching into a hole was lost when the hole's slit ran along the hole edge, as KLayout writes it.

## 1.7.1 (10 November 2026)

### New

**Choose the design cell.**  
In a file with several top-level cells, the tools take the one with the largest bounding box, never KLayout's
`$$$CONTEXT_INFO$$$`, or the cell given with `--cell`. Before, they took the first one, e.g. a MIM capacitor cell
instead of the circuit.

### Changed behaviour

- gds_prepare_for_EM keeps every layer above 200, unchanged: ports, `SUBGND`/`BACKSIDEGND` (250, 251),
  `REF_FOR_TRANSISTOR` (300), thermal heat sources and boundaries. Before, only 201 to 249 were kept.

### Fixes

- gds_removefill no longer stops on a port marker drawn as a zero-width line.

## 1.7.0 (22 October 2026)

### New

**Holes in ground planes.**  
Openings in ground planes are measured on the merged layer, so holes inside tiles and gaps between tiles count
alike. Only openings that repeat (20 times or more) are filled; a one-off opening, e.g. under an antenna, stays.
Used by setupEM's Simplify GDS and the gds2palace MCP server; off by default.

## Earlier versions

- 1.6.0 (21 October 2026): stackup-driven simplification as a library, `gds_simplify_for_em`, used by setupEM's
  Simplify GDS and the gds2palace MCP server. See [Use from Python](../README.md#use-from-python-stackup-driven-simplification).
- 1.5.0 (7 October 2026): repeated holes that only appear after merging the pieces of a metal mesh are filled.
- 1.4.0 (7 October 2026): LBE layer (157).
- 1.3.0 (5 October 2026): via arrays merged only within a distance (`--via-merge-size`, default 2 µm), never across
  different metal shapes.
- 1.2.0 (11 September 2026): geometry-based algorithms in every tool instead of fixed rules; `--max-hole-area`.
- 1.1 (6 September 2026): fixes.
- 1.0 (16 August 2026): first version as a pip package.
