# Render from this directory:
#   setwd("scripts/bookdown_episignatures_tutorial")

bookdown::render_book(
  input = "index.Rmd",
  output_format = "bookdown::bs4_book",
  params = list(run_code = FALSE),
  new_session = TRUE
)
