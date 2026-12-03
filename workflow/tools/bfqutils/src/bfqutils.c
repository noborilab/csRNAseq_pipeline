/*
 *   bfqutils: Ben's FastQ Utilities
 *   Copyright (C) 2025  Benjamin Jean-Marie Tremblay
 *
 *   This program is free software: you can redistribute it and/or modify
 *   it under the terms of the GNU General Public License as published by
 *   the Free Software Foundation, either version 3 of the License, or
 *   (at your option) any later version.
 *
 *   This program is distributed in the hope that it will be useful,
 *   but WITHOUT ANY WARRANTY; without even the implied warranty of
 *   MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 *   GNU General Public License for more details.
 *
 *   You should have received a copy of the GNU General Public License
 *   along with this program.  If not, see <https://www.gnu.org/licenses/>.
 *
 */

#include <stdlib.h>
#include <stdio.h>
#include <string.h>
#include "bfqcollapse.h"
#include "bfqmerge.h"
#include "bfqstats.h"
#include "bfqtrimpe.h"
#include "bfqtrimse.h"
#include "version.h"

static void help(void) {
    printf(
        "bfqutils v%s  Copyright (C) %s  Benjamin Jean-Marie Tremblay\n"
        "Usage:  bfqutils <subcommand> [options]\n"
        "Available subcommands:\n"
        "    trimse     Adapter trimming for single-end reads\n"
        "    trimpe     Adapter trimming for paired-end reads via overlap analysis\n"
        "    merge      Paired-end read merging\n"
        "    stats      FastQ statistics\n"
        "    collapse   Collapse identical sequences into counted FASTA records\n"
        "    version    Print the version number and exit\n"
        "    help       Print this message and exit\n"
        "For subcommand usage, try: bfqutils <subcommand> -h\n"
        , BFQUTILS_VERSION, BFQUTILS_YEAR
    );
}

int main(int argc, char **argv) {
    if (argc < 2) {
        fprintf(stderr, "Error: Missing subcommand\n");
        help();
        return EXIT_FAILURE;
    }
    if (strcmp(argv[1], "version") == 0) {
        fprintf(stderr, "v%s\n", BFQUTILS_VERSION);
        return EXIT_SUCCESS;
    } else if (strcmp(argv[1], "help") == 0) {
        help();
        return EXIT_SUCCESS;
    } else if (strcmp(argv[1], "trimse") == 0) {
        return main_trimse(argc - 1, argv + 1);
    } else if (strcmp(argv[1], "trimpe") == 0) {
        return main_trimpe(argc - 1, argv + 1);
    } else if (strcmp(argv[1], "merge") == 0) {
        return main_merge(argc - 1, argv + 1);
    } else if (strcmp(argv[1], "stats") == 0) {
        return main_stats(argc - 1, argv + 1);
    } else if (strcmp(argv[1], "collapse") == 0) {
        return main_collapse(argc - 1, argv + 1);
    } else {
        fprintf(stderr, "Error: Unknown subcommand '%s'; try 'help' for usage\n", argv[1]);
        return EXIT_FAILURE;
    }
    return EXIT_SUCCESS;
}

