ss3_section <- function(lines, marker, header_start) {
  pos <- which(lines == marker)
  stopifnot(length(pos) == 1L)
  rest <- lines[seq.int(pos + 1L, length(lines))]
  header <- which(startsWith(rest, header_start))[1]
  stopifnot(!is.na(header))
  rest <- rest[seq.int(header, length(rest))]
  end <- which(!nzchar(trimws(rest)) | startsWith(trimws(rest), "#"))[1]
  stopifnot(!is.na(end), end > 2L)
  utils::read.table(
    text = paste(
      rest[seq_len(end - 1L)][
        !startsWith(trimws(rest[seq_len(end - 1L)]), "#")
      ],
      collapse = "\n"
    ),
    header = TRUE,
    check.names = FALSE,
    comment.char = "",
    stringsAsFactors = FALSE
  )
}
