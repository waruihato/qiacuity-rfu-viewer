# Calibration presets

One file per preset, named for the preset. Nothing here is built into the tool, because all
of it is specific to one instrument and one assay.

```
calibration/
  <config>.json        an exposure config and its crosstalk matrix   -> _EXAMPLE.json
  settings.json        shared detection settings (optional)
  assays/
    <panel>.json       target names and nesting for one panel       -> assays/_EXAMPLE.json
```

A file whose name starts with `_` is **not loaded**, which is how these templates and this
note sit here without being mistaken for presets. The file name becomes the preset's id
unless the file sets `id` explicitly.

Only the templates and this note are committed; real presets are gitignored, since they are
measured output. Back them up alongside your plates — they will not travel with a clone.

With no presets at all the viewer still gates, counts and computes drop-off. It just applies
no correction, offers no panels, and says so in the banner.

## What a crosstalk matrix is here

QIAcuity exports are **already compensated by the Software Suite**, so `K` is the *residual*:
what the Suite left behind. `K[target][source]` is the fraction of a source channel's rise
above baseline that still appears in the target. Corrected values solve

```
(I + K) · true = measured − baseline
```

per well, then the baseline is added back. A **negative** coefficient is normal and means the
Suite over-subtracted, so the correction gives signal back. The diagonal must be zero.

## Three things worth knowing before measuring one

**A matrix belongs to one exposure config and cannot be rescaled to another.** Only part of
the residual is dye overlap, which does scale with the ratio of exposure times; the rest is
the Suite's own compensation error, which scales with nothing. Measure each config you image
at — that is why these are per-config files.

**Plate format and probe identity do not matter.** Larger partitions are brighter, but a leak
fraction is a ratio, so brightness cancels. And only the fluorophore matters, not the oligo
carrying it, since the coefficient is set by the dye's emission spectrum. Gates are the
opposite on both counts, which is what reaction mixes are for.

**Co-occurring targets break matrix fitting.** Fitting needs partitions positive for exactly
one channel, so it returns nonsense wherever targets co-occur by construction — nested
transcripts on one mix, or multi-target plasmids. Coefficients above 1 are the tell. Gates
and matrix are also mutually dependent, since gates live in corrected space, so a fit has to
be iterated to a fixed point.

The reliable way is a **single-plex calibration plate**: one well per dye holding only that
assay's primers and probe, plus a no-template control. Every coefficient is then measured
with nothing confounded.

## How detection picks a config

The exports record no exposure or gain anywhere, so the config is read off the background:

```
score = median over the non-reference channels of  baseline(channel) / baseline(reference)
```

Background fluorescence scales with exposure time, so configs using different relative
exposures land at different scores. Being a ratio, it ignores plate format.

To set the ranges: run your plates once with no `detect` ranges set, read each score off the
banner, then give each config a range with clear air between them. The loader refuses to
start if two ranges overlap, since a plate would match both and the winner would depend on
the file names.

**A score in no config's range gets no correction.** That is deliberate: a plate corrected
with the wrong matrix looks entirely plausible, so declining beats guessing, and an
uncharacterised config should not be guessed into a characterised one.

Pick `detect_reference` in `settings.json` as the channel your configs treat most differently
from the rest — a channel deliberately held at a low exposure makes the ratios large and the
configs easy to separate. Defaults to `Y`.

## Renaming a preset

Plate layouts store a config's **id** when somebody pins a config by hand for an imaging step
(`config` in `data/.qv_layouts/<plate>.json`). Renaming a file changes its id, which orphans
those pins — the banner then reports the config as unrecognised rather than silently
mis-correcting, but you will want to fix them. Either set `id` in the file to keep the old id,
or update the ids in the layout files.
