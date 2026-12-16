#!/usr/bin/env Rscript
script_arg<-grep('^--file=',commandArgs(),value=TRUE)
if(!length(script_arg))stop('Run with Rscript.')
script_path<-sub('^--file=','',script_arg[1])
if(!file.exists(script_path))script_path<-gsub('~+~',' ',script_path,fixed=TRUE)
root<-dirname(normalizePath(script_path,mustWork=TRUE))
source(file.path(root,'R','proposed_test.R'))
source(file.path(root,'R','descriptives_and_figures.R'))
saved<-readRDS(file.path(root,'results','application_results.rds'))
make_wage_descriptives(saved,root)
make_original_style_wage_plots(saved,root)
writeLines(c('Original two-panel density illustration format retained.',
  'Left: fitted reference density with observed statistic and reference 95th percentile.',
  'Right: observed company-owned follow-up wages (blue) and mapped baseline wages (red).',
  'The panels use the corrected fit, original Gaussian density() defaults and original ggplot theme.',
  'Smooth tails beyond observed wage values do not represent raw wage support.'),
  file.path(root,'figures','figure_notes.txt'))
