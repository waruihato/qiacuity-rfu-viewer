# QIAcuity RFU viewer

A local, offline viewer for QIAcuity nanoplate dPCR **"RFU values"** exports. It draws a 1D
scatter per well the way the Software Suite does, ignores the Suite's own thresholds and calls,
and lets you gate every channel by hand.

On top of that it does three things the Suite does not:

- **Residual crosstalk correction, per exposure config.** The exports are already compensated by
  the Suite, so what gets corrected here is what the Suite left behind. Which config a plate was
  imaged at is worked out from the data, because the exports record no exposure or gain anywhere.
- **Reaction mixes.** A plate can hold several, each with its own target names, nesting and gates.
- **Nested drop-off classes**, counted off partition patterns with an occupancy correction.

Everything runs on `127.0.0.1`. Nothing is uploaded anywhere, and the tool makes no network
requests at all.

![none](https://img.shields.io/badge/python-3.9%2B-blue) ![none](https://img.shields.io/badge/deps-numpy%20%7C%20pandas-blue)

## Running it

**Windows: double-click `Run viewer.bat`.** It serves <http://127.0.0.1:8765/> and opens a browser.
Leave the console window open while you work — that is the server. Closing it stops the viewer.

The batch file handles the two things that go wrong on a fresh machine: no Python (it says so and
points at python.org — tick *Add python.exe to PATH*), and no numpy/pandas (it offers to install
them once, then carries on).

Anywhere else, or if you prefer a terminal:

```
python app.py                      # defaults to the data folder beside app.py, port 8765
python app.py SOME_FOLDER --port 8766 --no-browser
```

Needs Python 3.9+ with `numpy` and `pandas`. Arguments passed to `Run viewer.bat` go straight
through to `app.py`, so `"Run viewer.bat" --port 8766` works (quote it — the name has a space).

## Importing a plate

Plates live in the **`data`** folder beside `app.py`. It ships empty.

Use **Import plate…**, drag files onto the window, or copy them into `data/` yourself and press
**Rescan folder** — all three do the same thing. What you want from the Software Suite is the
**RFU values** export: the `.zip` holding all five channels, named like

```
<plate>_RFU_img1_G_Y_O_R_C_09_12_2026_01_34_10_UTC+11_00.zip
```

Loose `.csv` files of the same form work too. Uploads are checked for RFU channel files before
anything is written, so the Suite's whole-plate export (`exported-plate-<name>-<uuid>.zip`, which
runs to hundreds of MB and contains no RFU data) is refused by name rather than copied to no
effect. An imaging step appears only once **all five channels** from the same run are present; if
an import seems to do nothing, that is usually why.

### Getting the export right

This matters more than it looks. The Suite leaves RFU **blank** for any partition it invalidates,
and its invalid codes for blistering, low amplification and over-amplification all fire when a
channel's threshold sits inside or near a cluster. So **set every channel's threshold above all of
its data before exporting RFU**: deliberately useless calls, maximal RFU retention. You are gating
here anyway, so the Suite's calls are not wanted. On one plate this was worth 54,000 extra
partitions in a single channel.

## Calibration

Exposure configs, their crosstalk matrices and the assay presets are **not built in**. They are
read from the `calibration` folder beside `app.py`, because they are specific to one instrument and
one assay.

```
calibration/
  <config>.json           one exposure config: its matrix and its detection range
  settings.json           shared settings (channel order, detection reference)
  assays/<panel>.json     an assay panel: target names and nesting order
```

**One file per exposure config**, and the filename is the preset name — `HA_adapted.json` loads as
`HA_adapted`. Add a config by dropping a file in; nothing else needs editing.

> **The two configs and two panels that ship here were measured on one instrument running one
> assay. Treat them as worked examples, not as your calibration.** A matrix measured elsewhere
> will still be *applied* to your plates if their baselines happen to land in its detection range,
> and a plate corrected with the wrong matrix looks entirely plausible — the clusters tighten, the
> numbers move, nothing complains. Either measure your own and replace them, or delete them and
> run uncorrected, which the tool does cleanly and says so in the banner. The same goes for the
> assay panels: the exports name no targets, so those maps were worked out from data rather than
> read off a file, and they are offered on a click, never applied on their own. Files whose names
start with `_` or `.` are skipped, so [`_EXAMPLE.json`](calibration/_EXAMPLE.json),
[`assays/_EXAMPLE.json`](calibration/assays/_EXAMPLE.json) and
[`_README.md`](calibration/_README.md) document the format in place, next to the thing they
describe. Copy an `_EXAMPLE.json` to a real name and fill it in.

Without any calibration the viewer still gates, counts and computes drop-off. It just applies no
correction and offers no presets, and says so in the banner rather than quietly doing nothing.

A malformed calibration file stops the server with the reason, instead of starting half-applied: a
bad matrix would silently corrupt every corrected value on every plate, which is worse than not
starting. Checked on load: matrix shape and channel names, numeric cells, a zero diagonal, ordered
detection bounds, duplicate preset names, and **overlapping detection ranges** between configs.

### What a matrix is

`K[target][source]` is the fraction of a source channel's rise above baseline that still shows up
in the target. Corrected values solve

```
(I + K) · true = measured − baseline
```

per well, then the baseline is added back. A **negative** coefficient is normal and means the Suite
over-subtracted, so the correction gives signal back.

### Three things worth knowing before you measure your own

**A matrix belongs to one exposure config and cannot be rescaled to another.** Only part of the
residual is dye overlap, which does scale with the ratio of exposure times; the rest is the Suite's
own compensation error, which scales with nothing. Measure each config you image at.

**Plate format and probe identity do not matter.** Larger partitions are brighter, but a leak
fraction is a ratio, so brightness cancels. And only the fluorophore matters, not the oligo
carrying it, because the coefficient is set by the dye's emission spectrum. Gates are the opposite
on both counts — which is what reaction mixes are for.

**Co-occurring targets break matrix fitting.** Fitting needs partitions positive for exactly one
channel, so it returns nonsense wherever targets co-occur by construction, such as nested
transcripts on a single mix or a plate of multi-target plasmids. Coefficients above 1 are the tell.
Gates and matrix are also mutually dependent — gates live in corrected space — so a fit has to be
iterated to a fixed point. The reliable alternative is a **single-plex calibration plate**: one
well per dye holding only that assay's primers and probe, plus a no-template control.

### How config detection works

The score is the median, over the non-reference channels, of
`baseline(channel) / baseline(detect_reference)`. Background fluorescence scales with exposure
time, so configs using different relative exposures land at different scores; being a ratio, it
ignores plate format.

Run your plates once, read each score off the banner, and give each config's file a
`score_min`/`score_max` range with clear air between them. **A score in no config's range means no
correction** — deliberately. A plate corrected with the wrong matrix looks entirely plausible, so
declining beats guessing, and an uncharacterised config should not be guessed into a characterised
one. The banner always shows the score and whether the config was detected or chosen, and turns
amber if you override it against the data.

## Reaction mixes

A plate can hold several mixes, each with its **own target names, nesting order and gates**. Open
**Reaction mixes…**, name them, and click wells in the plate map to assign them — row and column
headers assign a whole row or column at once.

Or set them all from a file: **Plate layout… → Choose layout file…** takes a `.csv` with one line
per well.

| heading | |
|---|---|
| `Row` | row letter |
| `Column` | column number |
| `Sample` | optional; blank keeps the current name |
| `Reaction mix` | optional; blank leaves the well in the mix it is in |

**Export example layout** in the same dialog writes one with the open plate's own wells already in
it. A mix name already on the plate is reused with its targets and nesting; a new name makes a new,
unnamed mix. If any line is wrong, nothing is applied and the lines are listed.

The reason this exists: a fluorophore can carry a different probe in different wells of one plate.
The crosstalk matrix is shared, since that depends only on the dye, but the two probes can differ
in brightness and background by enough that a single gate across both is wrong.

In the UI this means:

- **Hover sets** defaults to **This mix**, so clicking a plot moves the gate on that mix's wells
  only. *All wells* and *One well* are still there.
- Auto-gating is per mix, so a new mix gets its own threshold rather than inheriting the plate's.
- One gate box per mix in the strip under the controls — type a number to level that mix.
- Drop-off renders one table per mix, each with that mix's own names and nesting.
- Wells in no mix are still plotted and gated, greyed out, but left out of drop-off.

### An imported plate arrives unnamed

Nothing about the assay is filled in for you. The exports contain no target, assay, probe or gene
column — only the channel letter — so the tool genuinely cannot know what is on a plate, and a
plate that came up pre-labelled would be showing you a guess dressed as a reading. Channels read
Green / Yellow / Orange / Red / Crimson until you say otherwise.

The same applies to the **nesting**, and that part matters more than the names: the chain decides
which target masks which, which sets the occupancy correction, so a wrong chain changes the
drop-off numbers without complaining. A new mix has no chain, and drop-off says so rather than
computing something plausible.

Panels you use repeatedly go in `calibration/assays/` — one file per panel, the filename being its
name — and apply in one click, names and nesting together, from **Reaction mixes… → Start from a
known panel**.

## Overview and export

The tool opens on **Overview**: every well against every channel, with concentration, 95%
confidence interval and negative partitions. A well with fewer than 100 negatives in a channel is
flagged and its concentration reads **too high**, here and on the channel tab; change the number on
the page and it is saved with the plate. Channels nobody has gated
yet are listed too, since an automatic gate finds positives even in an empty well.

**Export all channels**, available from every tab, writes one `.csv` line per well and channel:
concentration and interval, total / valid / positive / negative partitions, copies per partition,
cycled and partition volume, gate, mean RFU of each cluster, crosstalk correction used, and flag.

The interval is a Wilson score interval on the positive fraction, converted through the Poisson
formula. It covers counting error only. Wells under the
negatives threshold, and any with no negatives at all, are written as `too_high` with `N/A` for the
interval. Their partition counts are still given.

## Drop-off

For a nested panel — where every molecule carrying one target also carries the next — the viewer
reads each transcript class straight off the partition patterns rather than by subtracting channel
concentrations. For a partition showing exactly the suffix *{j..k}*:

```
P(pattern j) = (1 − exp(−m_j)) · exp(−S_{j−1})
```

inverted for `m_j`, where `S` is the cumulative molecules per partition. The `exp(+S)` factor
undoes masking: a longer transcript sharing a partition hides a shorter one, so the raw count
under-reads, badly at high occupancy.

Two columns to watch. **occupancy** is total molecules per partition for the chain, flagged above
1.5 where masking starts to dominate — note this is *not* saturation, since Poisson precision
stays flat out to about 98% positive. **inconsistent** counts partitions whose pattern cannot come
from nested molecules at all; above a few percent, the chain or a gate is wrong and nothing in that
row can be trusted. Pick any well to see the full pattern breakdown, including how the inconsistent
partitions break down and what each cause looks like.

The negatives threshold from Overview applies here too. A class reads **too high** when its own
target, or the one nested inside it, is under the threshold; classes that depend on neither keep
their numbers.

## Where things are kept

| what | where | committed? |
|---|---|---|
| plates | `data/` | no |
| mixes, target names, nesting, gates, imported sample names | `data/.qv_layouts/<plate>.json` | no |
| calibration | `calibration/*.json`, `calibration/assays/*.json` | yes |
| parsed-export cache | `.cache/` | no |

Layouts are plain JSON next to the data on purpose: gates are the expensive thing about a plate,
they survive a cleared browser, they travel with the data, and whoever opens the plate next sees
the same mixes. Safe to hand-edit — anything the UI does not recognise is left alone, and a mix
missing a field gets the default filled in.

`.cache/` is parsed exports and is purely a speed-up. Delete it whenever; the first load of each
imaging step just takes a moment again.

## Layout

```
app.py                      parsing, Poisson, detection, crosstalk, HTTP   (~800 lines)
index.html                  the entire UI, no build step, no dependencies  (~1250 lines)
calibration/                one file per exposure config; templates only in git
  assays/                   one file per assay panel
Run viewer.bat              Windows launcher
data/                       plates go here; ships empty
```

Two files and no toolchain, deliberately: this should still run in five years.

## Licence

MIT — see [LICENSE](LICENSE).
