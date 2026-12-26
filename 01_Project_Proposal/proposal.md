# Project proposal: Amplitude-Preserving Seismic Processing and AVO Analysis, North Viking Graben

*Approved on 26 December 2026, before any data were downloaded.*

## Problem

An AVO anomaly may come from the rock or from the processing. Multiples distort AVO, and so can the methods that remove them.

## Objective

Process one real marine line from raw shots, run eight controlled workflows and find which AVO responses stay the same. Tune at one well and test once at a second well.

## Data

Mobil AVO Viking Graben Line 12: 1,001 shots, 120 channels, 4 ms sampling, two wells with P velocity, S velocity and density. Public domain. Source: SEG open data.

## Method

Three on/off choices (shot and channel balancing, predictive deconvolution, parabolic Radon demultiple) give eight workflows. Everything else is fixed. Results are compared with synthetics from well logs, and the variation between workflows is split between the choices.

## Planned outputs

Processed and migrated sections, well ties, AVO stability map, structural interpretation, code and report.

## Changes made during the work

| Plan | What was done | Reason |
|---|---|---|
| Deconvolution for short multiples | Used for short ringing only | Water-layer multiples repeat every 0.5 s, too long for this filter |
| AVO on migrated gathers | Main AVO on unmigrated gathers, migrated as a check | Unmigrated data tied Well A better |
| Follow the unconformity | Followed the clearer reflector just above it | Automatic picks of the unconformity jumped between events |
| Use well data in LIS format | Read plain text files | The supplied files are text |
