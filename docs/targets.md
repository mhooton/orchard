# Targets and the Gaia database

The pipeline has to know which star in the field is the target, and where every star was on the night. Both come from
Gaia: a table of SPECULOOS targets, and a local copy of the catalogue.

## The 40 pc Target Table

The pipeline identifies a target by Gaia ID and by nothing else, so the target table is
what decides whether a star can be observed at all.

**Two files, one of them generated**

| File | Role |
|------|------|
| `ml_40pc.txt` | The sample as circulated. Source of truth for every astrophysical parameter. Never edited — nine analysis scripts outside this pipeline read it, including the pipeline and flare papers. |
| `ml_40pc_v2.csv` | What the pipeline reads. A generated artefact, rebuilt by `utils/build_target_table.py`; never hand-edited, so a new 40 pc release is a regeneration rather than a merge. |

`ml_40pc.txt` has a comma-separated header over whitespace-separated data rows. Readers use
`ascii.read(path, delimiter=' ', header_start=0, data_start=1)`, so the commas end up inside
the column names — the pipeline used to look up a column literally called `Gaia_ID,`. Only
`Program` escapes, because nothing follows it. Appending a column to that header silently
renames `Program` to `Program,`. The generated table simply uses one delimiter throughout.

**Identifiers**

The legacy `Gaia_ID` column holds a Gaia **DR2** source ID under an unqualified name. It
becomes two explicit columns, and either may be empty:

- `Gaia_DR2_ID` — empty for the four stars with no DR2 entry. Wolf 359 (Sp1056+0700) is the
  reason this matters: DR2's transit matching could not follow a star moving 4.7"/yr, so it
  has no DR2 row, and four years of SPECULOOS data were attributed to a G=16 background star.
- `Gaia_DR3_ID` — empty where DR3 has no counterpart, or where the DR2 source split into
  several DR3 sources. An identifier that cannot be pinned down is left out on purpose: the
  pipeline would otherwise adopt it at face value.

A DR2 source ID is **not** a DR3 source ID. Looking one up directly in `gaiadr3.gaia_source`
fails twice over — it returns nothing for a changed identifier, and where that number was
reused it returns a different star, silently. `gaiadr3.dr2_neighbourhood` is the table that
relates the two releases, and is what `utils/resolve_gaia_dr3_map.py` uses.

**Distances**

`parallax`, `DR3_dist_pc` and their errors come from Gaia DR3 via the resolved DR3
identifier. `Dis`/`e_Dis` are deliberately left alone: `M`, `R` and `T_eff` were derived from
them and have *not* been recomputed, so overwriting `Dis` would leave each row internally
inconsistent. Read `Dis` as "the distance the derived parameters assume" and `DR3_dist_pc` as
"the best distance we have".

**No row is ever dropped.** `low_conf_dist`, `dist_gt_40pc` and `flagged` (the criteria
Ben Rackham applied to the November 2024 revision, kept so the flags stay comparable) are
advisory columns, not a filter. The table's purpose is to find as many M and L dwarfs as
possible, so a star that has drifted beyond the 40 pc selection boundary stays in with the
flag set.

**Regenerating**

```bash
# offline and deterministic: a pure function of the three committed inputs
python3 -m utils.build_target_table /path/to/ml_40pc.txt -o ml_40pc_v2.csv

# only when the Gaia resolution itself needs rebuilding (this is the one
# part that touches the network)
python3 -m utils.resolve_gaia_dr3_map /path/to/ml_40pc.txt \
    --outdir calibration --report resolved.csv
```

The generator warns if the source row count changes, which is how a new sample release
announces itself.

**Which file the pipeline reads:** `TARGET_LIST` in the environment wins; otherwise
`ml_40pc_v2.csv` in the data root if present, falling back to `ml_40pc.txt`. Both formats are
read through `utils/target_list.py`, so either works.

## Local Gaia Database

The pipeline uses a local copy of Gaia DR3 cross-matched with 2MASS for fast astrometric calibration:

**Database Structure:**
- Sharded by declination (1° bins: -90_-89, -89_-88, ..., 89_90)
- Contains: RA, Dec (J2016), pmra, pmdec, parallax, G, G-RP, BP-RP, Teff, DR3 and DR2 IDs, J
- Size: ~41 GB
- Location: `$GAIADATABASEPATH`, in production `/gaia_database/gaia_dr3_unified_16jcut.db`
  (`orchard-server-spirit` still reads the older `gaia_tmass_16_jm_cut.db`)

**How it is built, and what it leaves out.** `gaia-tmass-sqlite/db_maker.py` keeps a DR3 source only
if its closest DR2 counterpart has 2MASS J < 16 through Gaia DR2's 2MASS cross-match, looked up in the
same 0.01° declination strip. That drops real stars DR2 never matched to 2MASS (mostly poor astrometry:
binaries) and some fast movers whose DR2 and DR3 positions fall in different strips: 470 targets of
`ml_40pc` on 2026-10-17. A star missing from the database cannot be identified as primary or secondary
on any night. Two hand-curated additions fill the gaps, each from a CSV in this repo:

- `custom_sources` table, from `calibration/supplementary_sources.csv`: objects in no Gaia release
  (synthetic IDs above 9e18); `python -m utils.supplementary_sources load`.
- rows in the band tables themselves, from `calibration/gaia_db_manual_rows.csv`: real Gaia stars
  the build left out, each with codes saying how every value was chosen;
  `python -m utils.gaia_db_manual_rows check` (read-only) and `apply`. `apply` records each row in the
  database's `manual_rows` table, so the database says which of its rows were made by hand and how
  (`python -m utils.gaia_db_manual_rows list`). It is idempotent: re-run it after any rebuild. It writes
  in place with a short lock, safe while jobs read the database; run it on appct inside orchard-server.

**Query Performance:**
- Local: 0.1-0.5s per field
- VizieR: 5-30s per field (network dependent)

**Advantage:** Enables rapid plate solving of 1000+ images per night without network dependency.
