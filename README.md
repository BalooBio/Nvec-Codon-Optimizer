# Cnidocyte Codon Optimization

This repository contains code for optimizing codon usage for recombinant protein expression in cnidocyte-producing organisms, with an initial focus on *Nematostella vectensis*.

## Overview
The tool computes codon usage frequencies from reference coding sequences and generates codon-optimized nucleotide sequences for heterologous target proteins. The intended application is exploratory evaluation of codon bias effects on recombinant protein expression in specialized secretory cell types.

## Functionality
- Parses reference coding sequences to calculate codon usage tables
- Optimizes input protein-coding sequences based on organism-specific codon preferences
- Outputs codon-optimized nucleotide sequences suitable for downstream synthesis

## Requirements
- Python 3.x
- Biopython
- pandas

## Usage
Scripts are designed to be run from the command line. Input sequences and configuration options are defined within the individual scripts or via input files, depending on use case.

## Notes
This code was developed as part of an internal research and development (IRAD) effort. The repository reflects a research prototype and has not been optimized for production use.
