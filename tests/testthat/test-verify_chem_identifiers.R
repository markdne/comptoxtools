# Input rows covering every resolution path and agreement class
fake_verify_input <- function() {
  tibble::tribble(
    ~chem_name,          ~casrn,     ~conc,
    "Benzene",           "71-43-2",  1,   # agree
    "Toluene",           "71-43-2",  2,   # disagree (expands to 2 rows)
    "Benzene",           NA,         3,   # single_id
    "Benzen",            "71-43-2",  4,   # agree, name via confirmed suggestion
    "Tolune",            "71-43-2",  5,   # partial, suggestion not confirmed
    "Mysterol",          NA,         6,   # single_id, via PubChem DTXSID
    "Ketonol old name",  "888-88-8", 7,   # agree, name via PubChem InChIKey
    "Novelide",          NA,         8,   # single_id, InChIKey only
    NA,                  NA,         9,   # no_match, nothing supplied
    "Glucose",           "71-43-2",  10,  # disagree, PubChem InChIKey vs CompTox
    "Unknownium",        "Nothing",  11   # no_match
  )
}

test_that("each row is resolved and classified (with PubChem fallback)", {
  local_fake_api()

  verified <- verify_chem_identifiers(
    fake_verify_input(),
    chem_id_cols = c(chem_name, casrn),
    pubchem_fallback = TRUE,
    progress = FALSE
  ) |>
    suppressMessages()

  expect_named(verified, c("chem_name", "casrn", "conc", .verify_output_cols))
  expect_equal(verified$conc, c(1, 2, 2, 3, 4, 5, 6, 7, 8, 9, 10, 10, 11))
  expect_equal(
    verified$agreement,
    c(
      "agree", "disagree", "disagree", "single_id", "agree", "partial",
      "single_id", "agree", "single_id", "no_match", "disagree", "disagree", "no_match"
    )
  )

  # Disagreeing row: one output row per chemical, CompTox data attached
  toluene_row <- dplyr::filter(verified, conc == 2)
  expect_setequal(toluene_row$dtxsid, c("DTXSID7021360", "DTXSID3039242"))
  expect_setequal(toluene_row$preferredName, c("Toluene", "Benzene"))
  expect_match(toluene_row$resolution_detail[[1]], "chem_name 'Toluene' -> DTXSID7021360 \\(comptox\\)")

  # Suggestion confirmed by the CASRN, with the suggested name shown
  expect_equal(verified$resolved_via[verified$conc == 4], "comptox; comptox_suggestion")
  expect_equal(verified$comptox_suggestion[verified$conc == 4], "Benzene")
  expect_match(
    verified$resolution_detail[verified$conc == 4],
    "chem_name 'Benzen' -> DTXSID3039242 (comptox_suggestion 'Benzene')",
    fixed = TRUE
  )
  expect_equal(sum(!is.na(verified$comptox_suggestion)), 1L)

  # PubChem DTXSID re-queried in CompTox, PubChem fields kept
  mysterol <- dplyr::filter(verified, conc == 6)
  expect_equal(mysterol$dtxsid, "DTXSID9999999")
  expect_equal(mysterol$preferredName, "Mysterol acid")
  expect_equal(mysterol$comptox_casrn, "999-99-9")
  expect_equal(mysterol$inchikey, "AAAAAAAAAAAAAA-UHFFFAOYSA-N")
  expect_equal(mysterol$pubchem_cid, 5001L)
  expect_equal(mysterol$resolved_via, "pubchem")

  # PubChem InChIKey found in CompTox
  ketonol <- dplyr::filter(verified, conc == 7)
  expect_equal(ketonol$dtxsid, "DTXSID8888888")
  expect_equal(ketonol$resolved_via, "comptox; pubchem")

  # PubChem compound unknown to CompTox: keyed on its InChIKey
  novelide <- dplyr::filter(verified, conc == 8)
  expect_true(is.na(novelide$dtxsid))
  expect_equal(novelide$inchikey, "CCCCCCCCCCCCCC-UHFFFAOYSA-N")
  expect_equal(novelide$pubchem_smiles, "CCN")

  # Ambiguous PubChem name noted in the detail
  expect_match(verified$resolution_detail[verified$conc == 10][[1]], "1 of 2 CIDs")

  expect_equal(verified$resolution_detail[verified$conc == 9], "no identifiers supplied")
})

test_that("without PubChem fallback, PubChem-only identifiers do not resolve", {
  local_fake_api()

  verified <- verify_chem_identifiers(
    fake_verify_input(),
    chem_id_cols = c(chem_name, casrn),
    progress = FALSE
  ) |>
    suppressMessages()

  expect_equal(verified$agreement[verified$conc == 6], "no_match")
  expect_equal(verified$agreement[verified$conc == 10], "partial")
  expect_true(all(is.na(verified$pubchem_cid)))
})

test_that("retry_no_hits = FALSE verifies with the batch search only", {
  local_fake_api()

  # Record every request so the GET searches can be counted
  requests <- list()
  local_mocked_bindings(
    perform_requests = function(reqs, ...) {
      requests <<- c(requests, reqs)
      return(fake_perform_requests(reqs, ...))
    }
  )

  is_comptox_get <- function(req) {
    is.null(req$body) && grepl("/chemical/search/equal/.+", req$url)
  }

  with_retry <- verify_chem_identifiers(
    fake_verify_input(),
    chem_id_cols = c(chem_name, casrn),
    pubchem_fallback = TRUE,
    progress = FALSE
  ) |>
    suppressMessages()

  expect_gt(sum(purrr::map_lgl(requests, is_comptox_get)), 0L)

  requests <- list()

  batch_only <- verify_chem_identifiers(
    fake_verify_input(),
    chem_id_cols = c(chem_name, casrn),
    pubchem_fallback = TRUE,
    progress = FALSE,
    retry_no_hits = FALSE
  ) |>
    suppressMessages()

  expect_equal(sum(purrr::map_lgl(requests, is_comptox_get)), 0L)

  # Every identifier here is either matched or truly absent in the batch
  # response, so the outcome is the same
  expect_equal(batch_only$agreement, with_retry$agreement)
  expect_equal(batch_only$dtxsid, with_retry$dtxsid)
})

test_that("PubChem synonyms confirm identifiers that CompTox and PubChem draw differently", {
  local_fake_api()

  df <- tibble::tribble(
    ~chem_name,          ~casrn,
    "Benzene isomer X",  "71-43-2",    # CASRN is a PubChem synonym, in CompTox
    "Benzene isomer X",  "01234-56-7", # CASRN is a PubChem synonym, nowhere else
    "Benzene isomer X",  "108-88-3"    # CASRN is not a synonym: real disagreement
  )

  verified <- verify_chem_identifiers(
    df,
    chem_id_cols = c(chem_name, casrn),
    pubchem_fallback = TRUE,
    progress = FALSE
  ) |>
    suppressMessages()

  expect_equal(verified$agreement, c("agree", "agree", "disagree", "disagree"))

  # Row 1: the name takes the CompTox chemical of its CASRN, and the PubChem
  # data stays on the row for comparison
  expect_equal(verified$dtxsid[[1]], "DTXSID3039242")
  expect_equal(verified$resolved_via[[1]], "comptox; pubchem_synonym")
  expect_equal(verified$inchikey[[1]], "UHOVQNZJYSORNB-UHFFFAOYSA-N")
  expect_equal(verified$pubchem_inchikey[[1]], "DDDDDDDDDDDDDD-UHFFFAOYSA-N")
  expect_match(
    verified$resolution_detail[[1]],
    "pubchem synonym: CID 9001 lists casrn '71-43-2' as a synonym",
    fixed = TRUE
  )

  # Row 2: the unknown CASRN (leading zero ignored) takes the PubChem compound
  expect_true(is.na(verified$dtxsid[[2]]))
  expect_equal(verified$inchikey[[2]], "DDDDDDDDDDDDDD-UHFFFAOYSA-N")
  expect_equal(verified$resolved_via[[2]], "pubchem; pubchem_synonym")
})

test_that("identifiers are normalised before synonym matching", {
  expect_equal(
    normalise_identifier(c(" Benzene  Isomer X", "0071-43-2", "71432", NA)),
    c("benzene isomer x", "71-43-2", "71-43-2", NA)
  )
})

test_that("search_suggestions = FALSE skips the suggestion tier", {
  local_fake_api()

  verified <- verify_chem_identifiers(
    fake_verify_input(),
    chem_id_cols = c(chem_name, casrn),
    progress = FALSE,
    search_suggestions = FALSE
  ) |>
    suppressMessages()

  # "Benzen" is no longer confirmed through its suggestion "Benzene"
  expect_equal(verified$agreement[verified$conc == 4], "partial")
  expect_false(any(grepl("comptox_suggestion", verified$resolved_via)))
})

test_that("identifiers whose search failed are labelled apart from unresolved ones", {
  local_fake_api()

  df <- tibble::tibble(chem_name = "Server Error Chem", casrn = "71-43-2")

  verified <- verify_chem_identifiers(df, chem_id_cols = c(chem_name, casrn), progress = FALSE) |>
    suppressMessages() |>
    suppressWarnings()

  expect_equal(verified$agreement, "partial")
  expect_match(verified$resolution_detail, "'Server Error Chem' -> search failed")
})

test_that("an identifier matching several chemicals is 'ambiguous' unless the row narrows it", {
  resolved <- resolve_identifier(c("DTXSID1", "DTXSID2"), character(), character(), NULL)
  expect_equal(resolved$keys, c("DTXSID1", "DTXSID2"))

  narrowed <- resolve_identifier(c("DTXSID1", "DTXSID2"), character(), character(), "DTXSID2")
  expect_equal(narrowed$keys, "DTXSID2")

  unconfirmed <- resolve_identifier(character(), "DTXSID3", character(), "DTXSID2")
  expect_length(unconfirmed$keys, 0L)

  expect_false(has_disjoint_sets(list(c("A", "B"), "A")))
  expect_true(has_disjoint_sets(list("A", "B")))
})

test_that("inputs are validated", {
  withr::local_envvar(CTX_API_KEY = "k")
  df <- tibble::tibble(chem_name = "Benzene", casrn = "71-43-2")

  expect_error(verify_chem_identifiers(df, chem_id_cols = chem_name), "at least 2")
  expect_error(
    verify_chem_identifiers(dplyr::mutate(df, dtxsid = "x"), chem_id_cols = c(chem_name, casrn)),
    "clash"
  )
  expect_error(
    verify_chem_identifiers(df, chem_id_cols = c(chem_name, casrn), pubchem_fallback = "yes"),
    "pubchem_fallback"
  )
  expect_error(
    verify_chem_identifiers(df, chem_id_cols = c(chem_name, casrn), retry_no_hits = NA),
    "retry_no_hits"
  )
})
