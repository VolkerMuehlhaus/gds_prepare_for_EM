# What's new

## Highlights

- Holes in merged metal are kept (1.9.1)
- Layers with a datatype, for stackup format 3.2 (1.9.0)
- gdstk instead of gdspy: 3 to 15 times faster, no more hangs (1.8.0)
- Only density-fill cutouts are filled; clearances around circuits and pad openings stay (1.8.0)
- The design cell is found automatically, or chosen with `--cell` (1.7.1)
- Repeated openings in ground planes filled, one-off openings kept (1.7.0)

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
