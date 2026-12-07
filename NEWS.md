# prolfquappPTMreaders 0.3.2

- Requires prolfqua >= 1.12.0: the site readers build their data with `prolfqua::build_lfqdata()` and keep the result of `remove_small_intensities()`, which now returns a new object.

# prolfquappPTMreaders 0.3.1

- The BGS example script calls prolfqua's lowercase getter `get_plotter()`; requires prolfqua >= 1.11.0.

# prolfquappPTMreaders 0.3.0

- Withdrawn: the site readers fill `qValue` again, not `identification_confidence`, and no longer floor it, matching prolfqua main; the work continues on a separate development branch.
- The FragPipe `FP_combined_STY` reader reads any `combined_site_*.tsv`, not only `combined_site_STY_*.tsv`, so site tables of other localised modifications, such as lysine succinylation (`combined_site_K_100.0160.tsv`), go through the same reader. The input folder must hold exactly one site table; with several it stops and names them, where a full FragPipe output folder would otherwise mix in the methionine-oxidation and N-terminal-acetylation sites.
- Splits the site keys with prolfquapp's `separate_hierarchy()`, which moved there from prolfqua 1.9.5; requires prolfquapp >= 2.11.2.
- The MSstats site reader no longer adds an `isotopeLabel` column or sets the isotope label; prolfqua 1.9.5 is label-free only.
- The FragPipe `combined_site_STY` reader hands over the best localization probability (`BLP`) of each site again. It was lost when the site annotation was reduced to protein level and not restored when the per-site annotation came back.
- The Spectronaut site reader (`BGS_site`) hands over `modAA`, `posInProtein` and `SequenceWindow` with each site, as the FragPipe and MSstats site readers do, so prophosqua can import a Spectronaut phospho DEA; it stopped at the missing columns. The residue and its position come from Spectronaut's own `PTM_SiteAA` and `PTM_SiteLocation`, the window is cut from the FASTA.

- New `MSSTATS_site` reader: a site-level table in MSstats long format
  (`ProteinName`, `Index`, `Run`, `Intensity`) now enters the pipeline
  directly. That is the format the PTM statistics literature publishes in --
  MSstatsPTM's converters emit it and its simulations are distributed in it --
  so data from that world no longer has to be turned into a search engine's
  output format first. As with the other site readers, the sequence window is
  cut from the FASTA, so the modified residue, its position and the window
  follow the same convention as the FragPipe and Spectronaut readers.
- Both FragPipe site readers now hand over the same per-site annotation --
  modified residue, position in the protein, and sequence window -- so a
  downstream analysis no longer has to tell the TMT and LFQ quantifications
  apart. The window is always cut from the FASTA, using one flank convention
  rather than the differing ones the input files ship.
- Sequence windows are reported as missing for a site whose protein is absent
  from the FASTA, instead of a window of placeholder residues that read like a
  real one.
- New `get_sequence_windows()` (moved here from `prophosqua`, which is where the
  FASTA is read) and `parse_site_index()` for reading the residue and position
  out of a FragPipe site index.
- Package installation now declares its R 4.1 minimum and no longer installs
  the unused `prophosqua` dependency.
- PTM preprocessors now keep FASTA-derived `ProteinAnnotation` objects unique
  by protein ID, allowing protein metadata to propagate to every quantified
  site without treating site metadata as protein annotation.
- PTM preprocessors now work with the `AnalysisConfiguration` objects returned
  by current `prolfquapp` releases.
- Began tracking user-visible changes in `NEWS.md`. For changes before this version, see the git history.
