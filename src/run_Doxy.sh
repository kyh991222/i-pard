#!/usr/bin/env bash

doxygen Doxyfile
cd Doc/html
python -m http.server 8000
