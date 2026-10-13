/******************************************************************************
 *                                                                            *
 * glm_balance.c                                                              *
 *                                                                            *
 *  mass balance file for glm                                                 *
 *                                                                            *
 * Developed by :                                                             *
 *     AquaticEcoDynamics (AED) Group                                         *
 *     School of Agriculture and Environment                                  *
 *     The University of Western Australia                                    *
 *                                                                            *
 *     http://aquatic.science.uwa.edu.au/                                     *
 *                                                                            *
 * Copyright 2019-2026 : The University of Western Australia                  *
 *                                                                            *
 *  This file is part of GLM (General Lake Model)                             *
 *                                                                            *
 *  GLM is free software: you can redistribute it and/or modify               *
 *  it under the terms of the GNU General Public License as published by      *
 *  the Free Software Foundation, either version 3 of the License, or         *
 *  (at your option) any later version.                                       *
 *                                                                            *
 *  GLM is distributed in the hope that it will be useful,                    *
 *  but WITHOUT ANY WARRANTY; without even the implied warranty of            *
 *  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the             *
 *  GNU General Public License for more details.                              *
 *                                                                            *
 *  You should have received a copy of the GNU General Public License         *
 *  along with this program.  If not, see <http://www.gnu.org/licenses/>.     *
 *                                                                            *
 ******************************************************************************/

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/types.h>
#include <sys/stat.h>
#ifndef _WIN32
  #include <unistd.h>
#else
  #include <direct.h>
  #ifndef S_ISDIR
  #define S_ISDIR(mode) (mode & _S_IFDIR)
  #endif
  #define mkdir(path, mode) _mkdir(path)
  #define stat _stat
#endif

#include "glm.h"

#include "glm_types.h"
#include "glm_const.h"
#include "glm_globals.h"

#include "aed_time.h"
#include "aed_csv.h"
#include "glm_csv.h"
#include "glm_ncdf.h"
#include "glm_wqual.h"
#include "glm_balance.h"

static int mbf = -1;
static int mbnv = 0;

//# mb_idx codes: -2 = heat (Temp), -1 = salt (Salinity), >= 0 = WQ variable
//# index, MB_UNKNOWN = a name that is not a WQ variable (reported, then 0)
#define MB_UNKNOWN -3

//------------------------------------------------------------------------------
// These for mass balance
//------------------------------------------------------------------------------
static AED_REAL *mb_ifvar = NULL;
static AED_REAL *mb_ofvar = NULL;
static AED_REAL *mb_lkvar = NULL;
static int      *mb_idx = NULL;


/******************************************************************************
 ******************************************************************************/
void mb_add_inflows(AED_REAL vol, AED_REAL inTemp, AED_REAL inSalt, AED_REAL *wq_vars)
{
    int i;
    if ( mbf < 0 ) return;

    //# if / else-if / else: with two separate ifs, the heat entry (-2) also
    //# fell through to the WQ branch and added wq_vars[-2]*vol
    for (i = 0; i < mbnv; i++) {
        if ( mb_idx[i] == -2 )
            mb_ifvar[i] +=  (inTemp * vol);
        else if ( mb_idx[i] == -1 )
            mb_ifvar[i] +=  (inSalt * vol);
        else if ( mb_idx[i] >= 0 )
            mb_ifvar[i] += (wq_vars[mb_idx[i]] * vol);
    }
}
/*++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++*/


/******************************************************************************
 ******************************************************************************/
void mb_sub_outflows(int layer, AED_REAL subvol)
{
    int i;
    if ( mbf < 0 ) return;

    for (i = 0; i < mbnv; i++) {
        if ( mb_idx[i] == -2 )
            mb_ofvar[i] +=  (Lake[layer].Temp * subvol);
        else if ( mb_idx[i] == -1 )
            mb_ofvar[i] +=  (Lake[layer].Salinity * subvol);
        else if ( mb_idx[i] >= 0 )
            mb_ofvar[i] += (_WQ_Vars(mb_idx[i], layer) * subvol);
    }
}
/*++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++*/


/******************************************************************************
 * open the mass balance debug file                                           *
 ******************************************************************************/
void open_balance(const char *out_dir, const char *balance_fname,
              int balance_varnum, const char**balance_vars, const char *timefmt)
{
    int i;
    size_t l;
    VARNAME mbs;
    struct stat sb;

    if ( out_dir != NULL ) {
        if ( stat(out_dir, &sb) ) {
            fprintf(stderr, "Directory \"%s\" does not exist - attempting to create it\n", out_dir);
            if ( mkdir(out_dir, S_IRWXU | S_IRWXG | S_IROTH | S_IXOTH) ) {
                fprintf(stderr, "mkdir failed\n");
                exit(1);
            }
        } else if ( ! S_ISDIR(sb.st_mode) ) {
            fprintf(stderr, "Name given in out_dir (%s) is not a directory\n", out_dir);
            exit(1);
        }
    }

    if ( (mbf = open_csv_output(out_dir, balance_fname)) < 0 ) {
        fprintf(stderr, "Failed to create '%s'\n", balance_fname);
        exit(1) ;
    }

    mb_ifvar = calloc(balance_varnum, sizeof(AED_REAL));
    mb_ofvar = calloc(balance_varnum, sizeof(AED_REAL));
    mb_lkvar = calloc(balance_varnum, sizeof(AED_REAL));
    mb_idx   = calloc(balance_varnum, sizeof(int));

    l = sizeof(VARNAME) - 1;
    csv_header_start(mbf);
    for (i = 0; i < balance_varnum; i++) {
        snprintf(mbs, l, "Inf %s", balance_vars[i]);
        csv_header_var(mbf, mbs);
        snprintf(mbs, l, "Lake %s", balance_vars[i]);
        csv_header_var(mbf, mbs);
        snprintf(mbs, l, "Out %s", balance_vars[i]);
        csv_header_var(mbf, mbs);

        mb_ifvar[i] = 0.0;
        mb_ofvar[i] = 0.0;
        mb_lkvar[i] = 0.0;

        if ( strcmp(balance_vars[i], "Heat") == 0 )
             mb_idx[i] = -2;
        else if ( strcmp(balance_vars[i], "Salt") == 0 )
             mb_idx[i] = -1;
        else {
            l = strlen(balance_vars[i]);
            mb_idx[i] = wq_var_index_c(balance_vars[i], &l);
            //# not found is returned as -1, which would be read as salt
            if ( mb_idx[i] < 0 ) {
                fprintf(stderr, "     WARNING: balance variable '%s' is not a WQ variable; it will be reported as 0\n",
                                balance_vars[i]);
                mb_idx[i] = MB_UNKNOWN;
            }
        }
    }
    csv_header_end(mbf);

    mbnv = balance_varnum;
}
/*++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++*/


/******************************************************************************
 * Write the mass balance file.                                               *
 ******************************************************************************/
void write_balance(int jday)
{
    char ts[64];
    int i, j;

    if ( mbf < 0 ) return;

    write_time_string(ts, jday, 0);

    write_csv_start(mbf, ts);

    for (i = 0; i < mbnv; i++) {
        //# lake total over ALL layers (the loop stopped before the surface
        //# layer), with the same if / else-if / else as above
        for (j = botmLayer; j <= surfLayer; j++) {
            if ( mb_idx[i] == -2 )
                 mb_lkvar[i] +=  (Lake[j].Temp * Lake[j].LayerVol);
            else if ( mb_idx[i] == -1 )
                 mb_lkvar[i] +=  (Lake[j].Salinity * Lake[j].LayerVol);
            else if ( mb_idx[i] >= 0 )
                 mb_lkvar[i] +=  (_WQ_Vars(mb_idx[i], j) * Lake[j].LayerVol);
        }

        //# write in the order of the header: "Inf", "Lake", "Out" (the lake
        //# and outflow values were written the other way round)
        write_csv_val(mbf, mb_ifvar[i]);
        write_csv_val(mbf, mb_lkvar[i]);
        write_csv_val(mbf, mb_ofvar[i]);

        mb_ifvar[i] = 0.0;
        mb_ofvar[i] = 0.0;
        mb_lkvar[i] = 0.0;
    }

    write_csv_end(mbf);
}
/*++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++*/


/******************************************************************************
 * Close files and plots                                                      *
 ******************************************************************************/
void close_balance()
{
    if ( mbf >= 0 ) close_csv_output(mbf);
}
/*++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++*/
