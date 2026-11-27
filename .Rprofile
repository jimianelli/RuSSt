# Prefer the private package build when starting R in this checkout.
local({
  russt_library <- file.path(getwd(), ".local", "library")
  if (dir.exists(file.path(russt_library, "RuSSt"))) {
    .libPaths(c(russt_library, .libPaths()))
  }
})
