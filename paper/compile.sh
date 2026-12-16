#!/bin/bash

# LaTeX compilation script for lp944-20_letter.tex
# This script compiles the paper with bibliography

set -e  # Exit on error

# Colors for output
RED='\033[0;31m'
GREEN='\033[0;32m'
YELLOW='\033[1;33m'
NC='\033[0m' # No Color

echo -e "${YELLOW}Starting LaTeX compilation...${NC}"

# Get the directory where the script is located
SCRIPT_DIR="$( cd "$( dirname "${BASH_SOURCE[0]}" )" && pwd )"
cd "$SCRIPT_DIR"

TEXFILE="lp944-20_letter"

# The first LaTeX errors of the log, each with the input line it occurred on
show_errors() {
    grep -m 5 -A 2 '^!' "${TEXFILE}.log" || tail -n 20 "${TEXFILE}.log"
}

# First pass
echo -e "${GREEN}[1/4] Running pdflatex (first pass)...${NC}"
pdflatex -interaction=nonstopmode "${TEXFILE}.tex" > /dev/null 2>&1 || {
    echo -e "${RED}Error in first pdflatex pass (from ${TEXFILE}.log):${NC}"
    show_errors
    exit 1
}

# BibTeX pass
echo -e "${GREEN}[2/4] Running bibtex...${NC}"
bibtex "${TEXFILE}" > /dev/null 2>&1 || {
    echo -e "${RED}Error in bibtex (from ${TEXFILE}.blg):${NC}"
    tail -n 15 "${TEXFILE}.blg"
    exit 1
}

# Second pass
echo -e "${GREEN}[3/4] Running pdflatex (second pass)...${NC}"
pdflatex -interaction=nonstopmode "${TEXFILE}.tex" > /dev/null 2>&1 || {
    echo -e "${RED}Error in second pdflatex pass (from ${TEXFILE}.log):${NC}"
    show_errors
    exit 1
}

# Third pass
echo -e "${GREEN}[4/4] Running pdflatex (third pass)...${NC}"
pdflatex -interaction=nonstopmode "${TEXFILE}.tex" > /dev/null 2>&1 || {
    echo -e "${RED}Error in third pdflatex pass (from ${TEXFILE}.log):${NC}"
    show_errors
    exit 1
}

# Citations and references still undefined after the last pass: they show as "?" in the PDF, and the log
# that names them is deleted below
undefined=$(grep -oE "(Citation|Reference) \`[^']+' on page" "${TEXFILE}.log" | sed 's/ on page$//' | sort -u)
if [ -n "$undefined" ]; then
    echo -e "${YELLOW}Undefined in the PDF:${NC}"
    echo "$undefined" | sed 's/^/  /'
fi

# Clean up auxiliary files (optional)
echo -e "${YELLOW}Cleaning up auxiliary files...${NC}"
rm -f *.aux *.log *.bbl *.blg *.out *.toc *.lof *.lot *.fls *.fdb_latexmk *.synctex.gz

echo -e "${GREEN}✓ Compilation successful! Output: ${TEXFILE}.pdf${NC}"
