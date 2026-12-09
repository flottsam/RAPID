
# ========================================================================================
# rapid daily operational processing
# ========================================================================================

# set project working directory ------------------------------------------------
setwd("D:/Projects/RAPID")

library(here)

# define daily processing sequence ---------------------------------------------
scripts <- c(
  "sport_lis_acquisition.R",
  "paw_localization.R",
  "paw_aggregation.R"
)

# verify required scripts exist
stopifnot(all(file.exists(here(scripts[1]),
                          here(scripts[2]),
                          here(scripts[3]))))

# define script execution function --------------------------------------------
run_script <- function(script) {
  
  start_time <- Sys.time()
  
  message("\n", strrep("=", 80))
  message("starting: ", script)
  message("start time: ", start_time)
  message(strrep("=", 80))
  
  # execute script in a separate r environment
  source(here(script), local = new.env(parent = globalenv()), print.eval = TRUE)
  
  # report processing time
  end_time <- Sys.time()
  
  message("completed: ", script)
  message("elapsed minutes: ",
          round(as.numeric(difftime(end_time, start_time, units = "mins")), 2))
  
  gc()
}

# execute daily workflow -------------------------------------------------------
rapid_start <- Sys.time()

message("rapid daily processing started: ", rapid_start)

tryCatch({
  
  for (script in scripts) {
    run_script(script)
  }
  
  message("\nrapid daily processing completed successfully")
  
}, error = function(e) {
  
  message("\nrapid daily processing failed: ", conditionMessage(e))
  stop(e)
  
})

# report total processing time -------------------------------------------------
rapid_end <- Sys.time()

message("completed: ", rapid_end)
message("total elapsed minutes: ",
        round(as.numeric(difftime(rapid_end, rapid_start, units = "mins")), 2))