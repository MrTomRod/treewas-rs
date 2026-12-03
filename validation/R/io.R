# I/O helpers for the fixture generator: JSON writer (exact doubles), TSV matrix
# writer, bit-packing, digests.  Sourced by validation/gen_fixtures.R.
#
# Number formatting: doubles are written with the SHORTEST of %.15g/%.16g/%.17g
# that round-trips exactly (checked with as.numeric()); this is lossless.
# Non-finite values cannot be written as JSON numbers, so they are written as
# the strings "NaN", "NA", "Inf", "-Inf".

fmt_dbl <- function(x) {
  out <- character(length(x))
  fin <- is.finite(x)
  if (any(fin)) {
    v <- x[fin]
    s <- sprintf("%.15g", v)
    bad <- as.numeric(s) != v
    if (any(bad)) {
      s[bad] <- sprintf("%.16g", v[bad])
      bad2 <- as.numeric(s) != v
      if (any(bad2)) s[bad2] <- sprintf("%.17g", v[bad2])
    }
    # normalise negative zero
    s[v == 0] <- "0"
    out[fin] <- s
  }
  out[is.na(x) & !is.nan(x)] <- "\"NA\""
  out[is.nan(x)] <- "\"NaN\""
  out[!fin & !is.na(x) & x > 0] <- "\"Inf\""
  out[!fin & !is.na(x) & x < 0] <- "\"-Inf\""
  out
}

json_str <- function(x) {
  x <- as.character(x)
  x <- gsub("\\", "\\\\", x, fixed = TRUE)
  x <- gsub("\"", "\\\"", x, fixed = TRUE)
  x <- gsub("\n", "\\n", x, fixed = TRUE)
  x <- gsub("\r", "\\r", x, fixed = TRUE)
  x <- gsub("\t", "\\t", x, fixed = TRUE)
  ifelse(is.na(x), "null", paste0("\"", x, "\""))
}

# arr(x): force a JSON array even for length-1 atomic vectors.
arr <- function(x) { if (is.null(x)) x <- list(); structure(x, json_array = TRUE) }

# Atomic -> vector of JSON element strings.
atomic_elems <- function(x) {
  if (is.factor(x)) x <- as.character(x)
  if (is.logical(x)) ifelse(is.na(x), "null", ifelse(x, "true", "false"))
  else if (is.integer(x)) ifelse(is.na(x), "null", as.character(x))
  else if (is.numeric(x)) fmt_dbl(x)
  else json_str(x)
}

# Convert an R object to a JSON string.
#  - NULL -> null; length-1 atomic -> scalar (unless arr()); other atomic -> array
#  - NA in character/logical/integer vectors -> null ; NA/NaN/Inf doubles -> strings
#  - named list -> object; unnamed list -> array
#  - data.frame -> array of row objects
#  - matrix -> array of rows
to_json <- function(x) {
  if (is.null(x)) return("null")
  if (is.data.frame(x)) {
    rows <- lapply(seq_len(nrow(x)), function(i) as.list(x[i, , drop = FALSE]))
    rows <- lapply(rows, function(r) lapply(r, function(v) if (is.factor(v)) as.character(v) else v))
    return(to_json(unname(rows)))
  }
  if (is.matrix(x) && !is.list(x)) {
    return(paste0("[", paste(vapply(seq_len(nrow(x)), function(i) to_json(arr(unname(x[i, ]))),
                                    character(1)), collapse = ","), "]"))
  }
  if (is.list(x)) {
    if (length(x) == 0) return(if (is.null(names(x))) "[]" else "{}")
    if (!is.null(names(x)) && all(names(x) != "")) {
      return(paste0("{", paste0(json_str(names(x)), ":", vapply(x, to_json, character(1)),
                                collapse = ","), "}"))
    }
    return(paste0("[", paste(vapply(x, to_json, character(1)), collapse = ","), "]"))
  }
  el <- atomic_elems(x)
  if (length(x) == 1 && is.null(attr(x, "json_array"))) return(el)
  paste0("[", paste(el, collapse = ","), "]")
}

write_json <- function(x, path, gz = FALSE) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  s <- to_json(x)
  con <- if (gz) gzfile(path, "wb", compression = 9) else file(path, "wb")
  on.exit(close(con))
  writeBin(charToRaw(paste0(s, "\n")), con)
  invisible(path)
}

# Size-based gz policy for JSON: files whose uncompressed JSON text exceeds
# `limit` bytes are written as <path>.gz instead of <path>.
write_json_auto <- function(x, path, limit = 262144) {
  s <- to_json(x)
  gz <- nchar(s, type = "bytes") > limit
  p <- if (gz) paste0(path, ".gz") else path
  dir.create(dirname(p), recursive = TRUE, showWarnings = FALSE)
  con <- if (gz) gzfile(p, "wb", compression = 9) else file(p, "wb")
  writeBin(charToRaw(paste0(s, "\n")), con)
  close(con)
  invisible(p)
}

# Matrix -> TSV with header "id<TAB>colnames" and row names in the first column.
# logical -> 0/1 ; NA -> NA ; doubles -> shortest round-trip repr.
tsv_cells <- function(m) {
  if (is.logical(m)) {
    v <- ifelse(is.na(m), "NA", ifelse(m, "1", "0"))
  } else if (is.integer(m)) {
    v <- ifelse(is.na(m), "NA", as.character(m))
  } else if (is.numeric(m)) {
    v <- fmt_dbl(m); v <- gsub("\"", "", v, fixed = TRUE); v[is.na(m) & !is.nan(m)] <- "NA"
  } else {
    v <- as.character(m); v[is.na(v)] <- "NA"
  }
  dim(v) <- dim(m)
  v
}

write_tsv_matrix <- function(m, path, id_header = "id") {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  gz <- grepl("\\.gz$", path)
  con <- if (gz) gzfile(path, "wb", compression = 9) else file(path, "wb")
  on.exit(close(con))
  rn <- rownames(m); if (is.null(rn)) rn <- as.character(seq_len(nrow(m)))
  cn <- colnames(m); if (is.null(cn)) cn <- as.character(seq_len(ncol(m)))
  writeBin(charToRaw(paste0(paste(c(id_header, cn), collapse = "\t"), "\n")), con)
  v <- tsv_cells(m)
  # write in row blocks to bound memory
  step <- max(1L, as.integer(2e6 %/% max(1, ncol(m))))
  for (s in seq(1, nrow(m), by = step)) {
    e <- min(nrow(m), s + step - 1)
    lines <- vapply(s:e, function(i) paste(c(rn[i], v[i, ]), collapse = "\t"), character(1))
    writeBin(charToRaw(paste0(paste(lines, collapse = "\n"), "\n")), con)
  }
  invisible(path)
}

# 0/1-bit rows packed as hex (MSB first; column 1 is the MSB of nibble 1;
# padded with 0 bits to a multiple of 4).  One line per row: "<id>\t<hex>".
bits_to_hex_rows <- function(m) {
  stopifnot(is.logical(m) || is.numeric(m))
  nc <- ncol(m); pad <- (4 - nc %% 4) %% 4
  digits <- c(0:9, letters[1:6])
  vapply(seq_len(nrow(m)), function(i) {
    b <- as.integer(m[i, ]); if (pad) b <- c(b, rep(0L, pad))
    q <- matrix(b, nrow = 4)
    paste(digits[q[1, ] * 8L + q[2, ] * 4L + q[3, ] * 2L + q[4, ] + 1L], collapse = "")
  }, character(1))
}

write_hex_matrix <- function(m, path) {
  hex <- bits_to_hex_rows(m)
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  con <- if (grepl("\\.gz$", path)) gzfile(path, "wb", compression = 9) else file(path, "wb")
  on.exit(close(con))
  writeBin(charToRaw(paste0(paste0(rownames(m), "\t", hex), collapse = "\n")), con)
  writeBin(charToRaw("\n"), con)
}

# md5 over the text "<row as 0/1 chars>\n" for each row (NA -> 'N').
matrix_digest <- function(m, tmpdir) {
  dir.create(tmpdir, recursive = TRUE, showWarnings = FALSE)
  f <- tempfile(tmpdir = tmpdir)
  on.exit(unlink(f))
  con <- file(f, "wb")
  for (i in seq_len(nrow(m))) {
    r <- m[i, ]
    ch <- ifelse(is.na(r), "N", ifelse(r, "1", "0"))
    writeBin(charToRaw(paste0(paste(ch, collapse = ""), "\n")), con)
  }
  close(con)
  unname(tools::md5sum(f))
}

write_text <- function(lines, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  writeLines(lines, path)
}

# Newick with full precision lengths (ape's write.tree uses digits = 10 by default)
write_newick <- function(tree, path, digits = 17) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  s <- ape::write.tree(tree, file = "", digits = digits)
  writeLines(s, path)
  # verify round trip of branch lengths
  t2 <- ape::read.tree(text = s)
  if (!is.null(tree$edge.length) && !isTRUE(all.equal(tree$edge.length[order(tree$edge[, 2])],
        t2$edge.length[order(t2$edge[, 2])], tolerance = 0)) && length(tree$tip.label) == length(t2$tip.label)) {
    # ordering of edges may differ after re-reading; only warn if the multisets differ
    if (!isTRUE(all.equal(sort(tree$edge.length), sort(t2$edge.length), tolerance = 0)))
      warning("newick branch length round-trip mismatch for ", path)
  }
  invisible(path)
}
