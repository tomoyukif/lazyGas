test_that(".e_call_source appends step, prompts, and response", {
  log_path <- tempfile(fileext = ".jsonl")
  testthat::local_mocked_bindings(
    llmChat = function(messages, ...) {
      jsonlite::toJSON(list(keywords = "Encodes starch."), auto_unbox = TRUE)
    },
    .package = "lazyGas"
  )
  res <- lazyGas:::.e_call_source(
    source = "keywords",
    gene_id = "G1",
    payload = list(Gene_ID = "G1"),
    system_prompt = "SYS",
    user_prompt = "USER",
    return_key = "keywords",
    llm = list(model = "mock-model", base_url = "http://127.0.0.1:9"),
    log_path = log_path,
    peak_id = 20L,
    pheno = "Leaf width"
  )
  expect_true(isTRUE(res$ok))
  expect_identical(res$text, "Encodes starch.")
  lines <- readLines(log_path, warn = FALSE, encoding = "UTF-8")
  expect_length(lines, 1L)
  row <- jsonlite::fromJSON(lines[[1L]])
  expect_identical(row$step, "generate")
  expect_identical(row$source, "keywords")
  expect_identical(row$gene_id, "G1")
  expect_identical(row$peak_id, "20")
  expect_identical(row$pheno, "Leaf width")
  expect_identical(row$model, "mock-model")
  expect_identical(row$system, "SYS")
  expect_identical(row$user, "USER")
  expect_match(row$response, "Encodes starch")
  expect_true(is.null(row$error) || !nzchar(row$error))
})

test_that("schema scrutiny is logged as a second call", {
  log_path <- tempfile(fileext = ".jsonl")
  n <- 0L
  testthat::local_mocked_bindings(
    llmChat = function(messages, ...) {
      n <<- n + 1L
      if (n == 1L) {
        return("not-json")
      }
      jsonlite::toJSON(list(keywords = "fixed prose"), auto_unbox = TRUE)
    },
    .package = "lazyGas"
  )
  res <- lazyGas:::.e_call_source(
    source = "keywords",
    gene_id = "G2",
    payload = list(Gene_ID = "G2"),
    system_prompt = "SYS",
    user_prompt = "USER",
    return_key = "keywords",
    llm = list(model = "mock-model", base_url = "http://127.0.0.1:9"),
    log_path = log_path,
    peak_id = 1L,
    pheno = "Amylose content"
  )
  expect_identical(res$text, "fixed prose")
  lines <- readLines(log_path, warn = FALSE, encoding = "UTF-8")
  expect_length(lines, 2L)
  steps <- vapply(lines, function(line) {
    jsonlite::fromJSON(line)$step
  }, character(1L))
  expect_identical(unname(steps), c("generate", "schema_scrutiny"))
  second <- jsonlite::fromJSON(lines[[2L]])
  expect_match(second$system, "audit and correct")
  expect_match(second$user, "not-json")
  expect_match(second$response, "fixed prose")
})

test_that("a missing log path does not write", {
  testthat::local_mocked_bindings(
    llmChat = function(messages, ...) {
      jsonlite::toJSON(list(keywords = "ok"), auto_unbox = TRUE)
    },
    .package = "lazyGas"
  )
  res <- lazyGas:::.e_call_source(
    source = "keywords",
    gene_id = "G3",
    payload = list(Gene_ID = "G3"),
    system_prompt = "SYS",
    user_prompt = "USER",
    return_key = "keywords",
    llm = list(model = "m", base_url = "http://127.0.0.1:9")
  )
  expect_identical(res$text, "ok")
})
