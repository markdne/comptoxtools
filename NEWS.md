# comptoxtools 0.1.0.9000

## Breaking changes

* All web requests now use httr2 instead of httr, furrr and progressr.
  Requests run concurrently through `httr2::req_perform_parallel()`, so a
  `future` plan is no longer needed (or used) by the search functions.
  `httr2 (>= 1.1.1)` is now in Imports.
* `get_struc_from_id()` has been removed; use `comptox_chem_details()`
  instead (see below).
* `rate_limit` is now the minimum number of seconds between requests across
  *all* concurrent requests, not per worker. `pubchem_dtxsid_search()`'s
  default of `0.2` therefore keeps to PubChem's 5 requests per second however
  many requests are in flight.
* `verify_chem_identifiers()`:
  * `"agree"` now needs two or more identifiers that all resolved. New
    classes: `"partial"` (some identifiers did not resolve), `"single_id"`
    (only one identifier supplied) and `"ambiguous"` (an identifier matched
    several chemicals and the row cannot narrow them down).
  * The `rank` column is dropped (it described a search, not a chemical).
  * New columns: `comptox_casrn`, `inchikey`, `pubchem_cid`,
    `pubchem_inchikey`, `pubchem_smiles`, `resolved_via` and
    `resolution_detail`.
* `pubchem_dtxsid_search()` returns new columns `namespace`, `search_status`,
  `pubchem_n_cids`, `inchikey` and `smiles`.
* `comptox_chem_search()` returns a new `search_status` column.

## New features

* `verify_chem_identifiers(pubchem_fallback = TRUE)` searches PubChem for
  identifiers with no direct CompTox match. PubChem DTXSIDs take part in the
  agreement check and are looked up in CompTox; PubChem compounds without a
  DTXSID are searched in CompTox by InChIKey, and otherwise keyed on their
  InChIKey.
* `verify_chem_identifiers()` gains a `comptox_suggestion` column holding the
  CompTox suggested name(s) that identified the chemical when an identifier
  was resolved through a suggestion; `resolution_detail` shows it too, e.g.
  `(comptox_suggestion 'LOSSBMNCLJUFRY-UHFFFAOYSA-N')`.
* `verify_chem_identifiers()` cross-checks identifiers resolved through
  PubChem against their compound's PubChem synonyms. When another identifier
  of the row (e.g. the CASRN) is listed as a synonym, the row no longer
  disagrees just because CompTox and PubChem draw the substance differently:
  the PubChem-resolved identifier takes the other identifier's CompTox
  chemical (or, if that identifier did not resolve, lends it the PubChem
  compound). These identifiers have `resolved_via = "pubchem_synonym"` and
  the CID and synonym are named in `resolution_detail`.
* `pubchem_dtxsid_search()` gains `return_synonyms` (default `FALSE`) to add
  a list-column of every PubChem synonym of each compound.
* `comptox_chem_search()` gains `search_suggestions` (default `FALSE`). When
  `TRUE`, the API's suggested names for unmatched identifiers are searched
  too, and matches replace the unmatched row with `search_status =
  "found_via_suggestion"` and the suggestion in the new `matched_suggestion`
  column. `verify_chem_identifiers()` gains `search_suggestions` (default
  `TRUE`, the previous behaviour) to switch off its own suggestion step, which
  only accepts a suggestion when another identifier in the row confirms it.
* `verify_chem_identifiers()` gains `retry_no_hits` (default `TRUE`, the
  previous behaviour). Set it to `FALSE` to verify with the batch `POST`
  search only, without retrying missed identifiers through individual `GET`
  requests. Identifiers whose CompTox request failed are now shown as
  `"search failed (search again)"` in `resolution_detail`, not `"unresolved"`.
* New `comptox_chem_details()` replaces `get_struc_from_id()`: the same
  DTXSID / DTXCID detail search with the same `results_type` choices and
  preferred column order, plus httr2 retries and rate limiting. Differences from
  `get_struc_from_id()`:
  * Columns are *reordered* rather than selected, so fields missing from the
    preferred order (e.g. ones EPA adds later) are kept after the listed
    columns instead of being silently dropped.
  * New `search_status` column (`"found"`, `"not_found"`, `"invalid"`,
    `"error"`) alongside `error`, which now gives the reason for every
    non-found row.
  * Identifiers are trimmed and upper-cased; blanks are dropped; values not
    shaped like a DTXSID / DTXCID are reported as `"invalid"` rather than
    sent to the API.
  * `api_key` defaults to `CTX_API_KEY`; new `rate_limit`, `max_active` and
    `progress` arguments.
* New `flag_duplicate_chems()` flags rows that refer to the same chemical, by
  DTXSID and then by InChIKey.
* `api_key` defaults to the `CTX_API_KEY` environment variable.
* `pubchem_dtxsid_search()` gains `namespace`, so InChI, InChIKey and SMILES
  input are looked up correctly (previously every identifier was treated as a
  name, so SMILES and InChI input failed).
* New `max_active` and `progress` arguments on the search functions.

* New `parse_casrn_dates()` and `convert_date_to_casrn()` recover CASRNs that
  Excel turned into dates (e.g. `"08/10/4292"` -> `"4292-10-8"`), in
  day-first, month-first, year-first and month-name formats, and optionally
  from Excel serial numbers. Each date is turned into every CASRN it could
  have come from and only readings with a correct check digit are kept;
  dates with several valid readings are reported as `"ambiguous"`, not
  guessed. These replace the previous `convert_date_to_casrn.R`; check any
  code that relied on its old arguments or return value.
* New `is_valid_casrn()` (format and check-digit test) and
  `standardise_casrn()` (spaces, leading zeros, missing hyphens).

## Bug fixes

* Failed requests (HTTP 5xx, time-outs) are now retried with back-off and,
  if they still fail, reported as `search_status = "error"` instead of being
  indistinguishable from "not found".
* `comptox_chem_search(retry_no_hits = FALSE)` no longer silently drops the
  identifiers of a failed batch.
* `comptox_chem_search()` matches batch results to inputs case-insensitively.
* `comptox_chem_search()` and `pubchem_dtxsid_search()` accept data frames
  whose identifier columns have different types (e.g. a numeric ID column).
* `comptox_chem_search()` returns an empty tibble *with* its usual columns
  when there are no identifiers.
* `deduplicate_chem_results()` squishes `input_data` identifiers the same way
  `comptox_chem_search()` does, so values with stray spaces join back to their
  results.
* `pubchem_dtxsid_search()` sends identifiers in the request body, so names
  containing `/` or other URL-reserved characters work.
* Undeclared-global NOTEs from `R CMD check` fixed.
* The column arguments of `calculate_toxprint_proportion()`,
  `calculate_toxprints_per_chem()` (`dataset_id_col`, `chem_id_col`),
  `umap_layout()` (`rowname_name`) and `umap_plot()` (`source_col`) now accept
  bare or quoted names; their defaults are written as strings (e.g.
  `"dataset"`). Results are unchanged.
