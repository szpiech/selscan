/* selscan -- a program to calculate EHH-based scans for positive selection in genomes
   Copyright (C) 2014-2024  Zachary A Szpiech
   This program is free software; you can redistribute it and/or modify
   it under the terms of the GNU General Public License as published by
   the Free Software Foundation; either version 3 of the License, or
   (at your option) any later version.
   This program is distributed in the hope that it will be useful,
   but WITHOUT ANY WARRANTY; without even the implied warranty of
   MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
   GNU General Public License for more details.
   You should have received a copy of the GNU General Public License
   along with this program; if not, write to the Free Software Foundation,
   Inc., 51 Franklin Street, Fifth Floor, Boston, MA 02110-1301  USA
*/

#include "selscan-cli.h"
#include "json.hpp"
#include <fstream>
#include <sstream>


void initalizeParameters(param_t &params,int argc, char *argv[]){
	params.setPreamble(PREAMBLE);
    params.addFlag(ARG_THREAD, DEFAULT_THREAD, "", HELP_THREAD);
    params.addFlag(ARG_ALGORITHM, DEFAULT_ALGORITHM, "", HELP_ALGORITHM);
    params.addFlag(ARG_FILENAME_POP1, DEFAULT_FILENAME_POP1, "", HELP_FILENAME_POP1);
    params.addFlag(ARG_FILENAME_POP2, DEFAULT_FILENAME_POP2, "", HELP_FILENAME_POP2);

    params.addFlag(ARG_FILENAME_POP1_THAP, DEFAULT_FILENAME_POP1_THAP, "", HELP_FILENAME_POP1_THAP);
    params.addFlag(ARG_FILENAME_POP2_THAP, DEFAULT_FILENAME_POP2_THAP, "", HELP_FILENAME_POP2_THAP);

    params.addFlag(ARG_FILENAME_POP1_TPED, DEFAULT_FILENAME_POP1_TPED, "", HELP_FILENAME_POP1_TPED);
    params.addFlag(ARG_FILENAME_POP2_TPED, DEFAULT_FILENAME_POP2_TPED, "", HELP_FILENAME_POP2_TPED);
    params.addFlag(ARG_FILENAME_POP1_VCF, DEFAULT_FILENAME_POP1_VCF, "", HELP_FILENAME_POP1_VCF);
    params.addFlag(ARG_FILENAME_POP2_VCF, DEFAULT_FILENAME_POP2_VCF, "", HELP_FILENAME_POP2_VCF);
    params.addFlag(ARG_FILENAME_MAP, DEFAULT_FILENAME_MAP, "", HELP_FILENAME_MAP);
    params.addFlag(ARG_PMAP, DEFAULT_PMAP, "", HELP_PMAP);
    params.addFlag(ARG_OUTFILE, DEFAULT_OUTFILE, "", HELP_OUTFILE);
    params.addFlag(ARG_CUTOFF, DEFAULT_CUTOFF, "", HELP_CUTOFF);
    params.addFlag(ARG_MAX_GAP, DEFAULT_MAX_GAP, "", HELP_MAX_GAP);
    params.addFlag(ARG_GAP_SCALE, DEFAULT_GAP_SCALE, "", HELP_GAP_SCALE);
    params.addFlag(ARG_IHS, DEFAULT_IHS, "", HELP_IHS);
    params.addFlag(ARG_XPNSL, DEFAULT_XPNSL, "", HELP_XPNSL);
    params.addFlag(ARG_UNPHASED, DEFAULT_UNPHASED, "", HELP_UNPHASED);
    params.addFlag(ARG_NSL, DEFAULT_NSL, "", HELP_NSL);
    params.addFlag(ARG_IHS_DETAILED, DEFAULT_IHS_DETAILED, "", HELP_IHS_DETAILED);
    params.addFlag(ARG_SOFT, DEFAULT_SOFT, "", HELP_SOFT);
    params.addFlag(ARG_XP, DEFAULT_XP, "", HELP_XP);
    params.addFlag(ARG_ALT, DEFAULT_ALT, "", HELP_ALT);
    params.addFlag(ARG_MAF, DEFAULT_MAF, "", HELP_MAF);
    params.addFlag(ARG_EHH, DEFAULT_EHH, "", HELP_EHH);

    params.addFlag(ARG_EHH12, DEFAULT_EHH12, "", HELP_EHH12);

    params.addFlag(ARG_QWIN, DEFAULT_QWIN, "", HELP_QWIN);
    //params.addFlag(ARG_SOFT_K, DEFAULT_SOFT_K, "SILENT", HELP_SOFT_K);
    params.addFlag(ARG_MAX_EXTEND, DEFAULT_MAX_EXTEND, "", HELP_MAX_EXTEND);
    params.addFlag(ARG_MAX_EXTEND_NSL, DEFAULT_MAX_EXTEND_NSL, "", HELP_MAX_EXTEND_NSL);
    params.addFlag(ARG_SKIP, DEFAULT_SKIP, "", HELP_SKIP);
    params.addFlag(ARG_KEEP, DEFAULT_KEEP, "", HELP_KEEP);
    params.addFlag(ARG_TRUNC, DEFAULT_TRUNC, "", HELP_TRUNC);
    params.addFlag(ARG_PI, DEFAULT_PI, "", HELP_PI);

    params.addFlag(ARG_MULTIALLELIC, DEFAULT_MULTIALLELIC, "", HELP_MULTIALLELIC);


    // params.addFlag(ARG_MISSING_FLAG, DEFAULT_MISSING_FLAG, "", HELP_MISSING_FLAG);
    // params.addFlag(ARG_IMPUTE_FLAG, DEFAULT_IMPUTE_FLAG, "", HELP_IMPUTE_FLAG);


    //params.addFlag(ARG_LOW_MEM, DEFAULT_LOW_MEM, "", HELP_LOW_MEM);
    params.addFlag(ARG_MULTI_CHR, DEFAULT_MULTI_CHR, "SILENT", HELP_MULTI_CHR);

    params.addFlag(ARG_PI_WIN, DEFAULT_PI_WIN, "", HELP_PI_WIN);
    params.addFlag(ARG_WAGH, DEFAULT_WAGH, "", HELP_WAGH);

    params.addFlag(ARG_MULTI_PARAMS, DEFAULT_MULTI_PARAMS, "", HELP_MULTI_PARAMS);

    params.addFlag(ARG_EHHS, DEFAULT_EHHS, "SILENT", HELP_EHHS);



    try
    {
        params.parseCommandLine(argc, argv);
    }
    catch (...)
    {
        throw runtime_error("Could not parse command line arguments.\n");
    }
}



/*
void validate_ranges_ehhs(const std::string& range_str) { // to allow for ranges in ehh
    //std::vector<std::pair<int, int>> ranges;
    std::stringstream ss(range_str);
    std::string token;

    while (std::getline(ss, token, ',')) {
        size_t dash_pos = token.find('-');
        if (dash_pos == std::string::npos) {
           HANDLE_ERROR_NOLOG("Invalid range format for --ehhs flag: " + token);
        }

        try {
            std::string start_str = token.substr(0, dash_pos);
            std::string end_str = token.substr(dash_pos + 1);

            // Ensure both parts are strictly digits (no dot, no sign)
            auto is_digits = [](const std::string& s) {
                return !s.empty() && std::all_of(s.begin(), s.end(), ::isdigit);
            };

            if (!is_digits(start_str) || !is_digits(end_str)) {
                HANDLE_ERROR_NOLOG("Non-integer value in range for --ehhs flag: " + token);
            }

            int start = std::stoi(start_str);
            int end = std::stoi(end_str);

            if (start > end) {
                //std::swap(start, end);
                HANDLE_ERROR_NOLOG("Invalid range format for --ehhs flag: " + token);
            }
                
        } catch (const std::invalid_argument&) {
            HANDLE_ERROR_NOLOG("Invalid number in range  for --ehhs flag: " + token);
        } catch (const std::out_of_range&) {
            HANDLE_ERROR_NOLOG("Number out of range in range for --ehhs flag: " + token);
        }
    }

    //return ranges;
}
    */

void validate_positions_ehhs(const std::string& pos_str) {
    std::stringstream ss(pos_str);
    std::string token;

    while (std::getline(ss, token, ',')) {
        // Ensure token is strictly digits (no dash, no dot, no sign)
        if (token.empty() || !std::all_of(token.begin(), token.end(), ::isdigit)) {
            HANDLE_ERROR_NOLOG("Invalid position format for --ehhs flag: " + token);
        }

        try {
            int pos = std::stoi(token);
            (void)pos; // unused, just validation
        } catch (const std::invalid_argument&) {
            HANDLE_ERROR_NOLOG("Invalid number in position for --ehhs flag: " + token);
        } catch (const std::out_of_range&) {
            HANDLE_ERROR_NOLOG("Number out of range in position for --ehhs flag: " + token);
        }
    }
}

// bool validateEhhRanges(const std::string& input, std::vector<std::pair<int, int>>& parsed_ranges) {
//     std::stringstream ss(input);
//     std::string token;

//     while (std::getline(ss, token, ',')) {
//         // Trim whitespace (optional)
//         token.erase(0, token.find_first_not_of(" \t\r\n"));
//         token.erase(token.find_last_not_of(" \t\r\n") + 1);

//         if (token.empty()) {
//             std::cerr << "Error: Empty range segment.\n";
//             return false;
//         }

//         if (!isValidRangeFormat(token)) {
//             std::cerr << "Error: Invalid range format: " << token << "\n";
//             return false;
//         }

//         size_t dash = token.find('-');
//         int start = std::stoi(token.substr(0, dash));
//         int end   = std::stoi(token.substr(dash + 1));

//         if (start > end) {
//             std::cerr << "Error: Start > End in range: " << token << "\n";
//             return false;
//         }

//         parsed_ranges.emplace_back(start, end);
//     }

//     return true;
// }





void getBaseParamFromCmdLine(param_t& params, param_main &p){
    p.hapFilename = params.getStringFlag(ARG_FILENAME_POP1);
    p.hapFilename2 = params.getStringFlag(ARG_FILENAME_POP2);
    p.mapFilename = params.getStringFlag(ARG_FILENAME_MAP);
    p.tpedFilename = params.getStringFlag(ARG_FILENAME_POP1_TPED);
    p.tpedFilename2 = params.getStringFlag(ARG_FILENAME_POP2_TPED);
    p.vcfFilename = params.getStringFlag(ARG_FILENAME_POP1_VCF);
    p.vcfFilename2 = params.getStringFlag(ARG_FILENAME_POP2_VCF);
    
    p.thapFilename = params.getStringFlag(ARG_FILENAME_POP1_THAP);
    p.thapFilename2 = params.getStringFlag(ARG_FILENAME_POP2_THAP);
    
    p.jsonFilename = params.getStringFlag(ARG_MULTI_PARAMS);

    p.TPED = false;
    if (p.tpedFilename.compare(DEFAULT_FILENAME_POP1_TPED) != 0) p.TPED = true;

    p.VCF = false;
    if (p.vcfFilename.compare(DEFAULT_FILENAME_POP1_VCF) != 0) p.VCF = true;

    p.THAP = false;
    if (p.thapFilename.compare(DEFAULT_FILENAME_POP1_THAP) != 0) p.THAP = true;


    p.outFilename = params.getStringFlag(ARG_OUTFILE);
    p.query = params.getStringFlag(ARG_EHH);
    p.query_ehh12 = params.getStringFlag(ARG_EHH12);

    p.numThreads = params.getIntFlag(ARG_THREAD);
    p.ALGORITHM = params.getStringFlag(ARG_ALGORITHM);
    p.SCALE_PARAMETER = params.getIntFlag(ARG_GAP_SCALE);
    p.MAX_GAP = params.getIntFlag(ARG_MAX_GAP);

    p.EHH_CUTOFF = params.getDoubleFlag(ARG_CUTOFF);
    p.MAF = params.getDoubleFlag(ARG_MAF);

    p.UNPHASED = params.getBoolFlag(ARG_UNPHASED);

    p.USE_PMAP = params.getBoolFlag(ARG_PMAP);
    p.ALT = params.getBoolFlag(ARG_ALT);
    p.WAGH = params.getBoolFlag(ARG_WAGH);
    p.CALC_IHS = params.getBoolFlag(ARG_IHS);
    p.CALC_XPNSL = params.getBoolFlag(ARG_XPNSL);
    p.CALC_NSL = params.getBoolFlag(ARG_NSL);

    p.WRITE_DETAILED_IHS = params.getBoolFlag(ARG_IHS_DETAILED);
    
    p.CALC_XP = params.getBoolFlag(ARG_XP);
    p.CALC_SOFT = params.getBoolFlag(ARG_SOFT);
    p.SINGLE_EHH = false;
    p.SINGLE_EHH12 = false;

    // p.EHH1K = params.getIntFlag(ARG_SOFT_K);

    if (p.query.compare(DEFAULT_EHH) != 0) p.SINGLE_EHH = true;
    if (p.query_ehh12.compare(DEFAULT_EHH12) != 0) p.SINGLE_EHH12 = true;


    p.QWIN = params.getIntFlag(ARG_QWIN);

    p.CALC_PI = params.getBoolFlag(ARG_PI);
    p.PI_WIN = params.getIntFlag(ARG_PI_WIN);

    
    p.MAX_EXTEND_NSL = params.getIntFlag(ARG_MAX_EXTEND_NSL); //p.MAX_EXTEND_NSL = ( params.getIntFlag(ARG_MAX_EXTEND_NSL) <= 0 ) ? hm.mapData.nloci : params.getIntFlag(ARG_MAX_EXTEND_NSL);
    p.MAX_EXTEND =  params.getIntFlag(ARG_MAX_EXTEND);
    p.TRUNC = params.getBoolFlag(ARG_TRUNC);

    // @UNCOMMENT
    //p.MISSING_ALLOWED = params.getBoolFlag(ARG_MISSING_FLAG);
    // if(params.getBoolFlag(ARG_IMPUTE_FLAG)){
    //     p.MISSING_MODE = "NO_IMPUTE";
    // }else{
    //     p.MISSING_MODE = "ONE_IMPUTE";
    // }

    p.CHR_LIST = params.getStringFlag(ARG_MULTI_CHR);
    p.MULTI_CHR = false;
    if (p.CHR_LIST.compare(DEFAULT_MULTI_CHR) != 0) p.MULTI_CHR = true;

    p.MULTI_MAF = false;
    p.MULTI_PARAMS = false;
    if (p.jsonFilename.compare(DEFAULT_MULTI_PARAMS) != 0) {
        p.MULTI_PARAMS = true;
    }

    p.SKIP = !params.getBoolFlag(ARG_KEEP);//params.getBoolFlag(ARG_SKIP);
    if(params.getBoolFlag(ARG_SKIP)){
        cerr << "WARNING: " << ARG_SKIP << " is now on by dafault.  This flag no longer has a function.\n";
    }

    p.EHHS_RANGES = params.getStringFlag(ARG_EHHS);
    if (p.EHHS_RANGES.compare(DEFAULT_EHHS) != 0) {
        validate_positions_ehhs(p.EHHS_RANGES); // error will be thrown if ranges are invalid
        p.CALC_EHHS = true;
    }
    if(p.CALC_EHHS && !(p.CALC_IHS || p.CALC_NSL)){
       p.CALC_IHS = true; // if ehhs is requested, also calculate ihs
       cerr << "WARNING: In current implementation, --ehhs flag also triggers computation of iHS.\n";
    }

    p.MULTI_ALLELIC = params.getBoolFlag(ARG_MULTIALLELIC);
    
}

//Returns 1 if error
//bool checkParameters(param_t &params,int argc, char *argv[]){
void checkParameters(param_main &p){

    // string hapFilename = p.hapFilename;
    // string hapFilename2 = p.hapFilename2;
    // string mapFilename = p.mapFilename;
    // string tpedFilename = p.tpedFilename;
    // string tpedFilename2 = p.tpedFilename2;
    // string vcfFilename = p.vcfFilename;
    // string vcfFilename2 = p.vcfFilename2;
    // bool TPED = p.TPED;
    // bool VCF = p.VCF;

    // bool TPED = false;
    // if (tpedFilename.compare(DEFAULT_FILENAME_POP1_TPED) != 0) TPED = true;

    // bool VCF = false;
    // if (vcfFilename.compare(DEFAULT_FILENAME_POP1_VCF) != 0) VCF = true;

    // U6: exactly one input format; the reference file (XP only) must be of
    // the same format. 3.0.1 rejected only VCF+TPED and (VCF|TPED)+HAP, and
    // other mixtures ran on one file or failed on an internal file name.
    {
        const bool HAPQ = p.hapFilename.compare(DEFAULT_FILENAME_POP1) != 0;
        const int nFormats = int(p.VCF) + int(p.TPED) + int(p.THAP) + int(HAPQ);
        if (nFormats > 1) {
            HANDLE_ERROR_NOLOG("Please choose only one of " + ARG_FILENAME_POP1_VCF + ", " + ARG_FILENAME_POP1_TPED
                               + ", " + ARG_FILENAME_POP1_THAP + " or " + ARG_FILENAME_POP1 + ".");
        }
        if (nFormats == 0) {
            HANDLE_ERROR_NOLOG("No input given: use one of " + ARG_FILENAME_POP1_VCF + ", " + ARG_FILENAME_POP1_TPED
                               + ", " + ARG_FILENAME_POP1_THAP + " or " + ARG_FILENAME_POP1 + ".");
        }
        struct RefArg { bool given; bool matches; string flag; };
        const RefArg refs[] = {
            { p.vcfFilename2.compare(DEFAULT_FILENAME_POP2_VCF) != 0, p.VCF, ARG_FILENAME_POP2_VCF },
            { p.tpedFilename2.compare(DEFAULT_FILENAME_POP2_TPED) != 0, p.TPED, ARG_FILENAME_POP2_TPED },
            { p.thapFilename2.compare(DEFAULT_FILENAME_POP2_THAP) != 0, p.THAP, ARG_FILENAME_POP2_THAP },
            { p.hapFilename2.compare(DEFAULT_FILENAME_POP2) != 0, HAPQ, ARG_FILENAME_POP2 },
        };
        string wantRef = p.VCF ? ARG_FILENAME_POP2_VCF : p.TPED ? ARG_FILENAME_POP2_TPED
                       : p.THAP ? ARG_FILENAME_POP2_THAP : ARG_FILENAME_POP2;
        bool haveRef = false;
        for (const auto &r : refs) {
            if (r.given && !r.matches) {
                HANDLE_ERROR_NOLOG(r.flag + " does not match the input format; use " + wantRef + " for the reference population.");
            }
            if (r.given && r.matches) haveRef = true;
        }
        if ((p.CALC_XP || p.CALC_XPNSL) && !haveRef) {
            HANDLE_ERROR_NOLOG("XP-EHH and XP-nSL need a reference population: use " + wantRef + ".");
        }

        // warnings for flags that have no effect (printed once)
        static bool warned = false;
        if (!warned) {
            if (p.USE_PMAP && p.mapFilename.compare(DEFAULT_FILENAME_MAP) != 0) {
                cerr << "WARNING: " << ARG_PMAP << " is set, so " << ARG_FILENAME_MAP << " " << p.mapFilename
                     << " is not used for genetic distance (physical positions are used).\n";
            }
            if (p.WAGH && !p.CALC_XP && !p.CALC_XPNSL) {
                cerr << "WARNING: " << ARG_WAGH << " applies only to XP-EHH/XP-nSL and is ignored.\n";
            }
            warned = true;
        }
    }
    
	// string outFilename = params.getStringFlag(ARG_OUTFILE);
    // string query = params.getStringFlag(ARG_EHH);


    //bool TRUNC = params.getBoolFlag(ARG_TRUNC);

    // int EHH1K = params.getIntFlag(ARG_SOFT_K);


    // bool TRUNC = p.TRUNC;
    // int EHH1K = 2; //params.getIntFlag(ARG_SOFT_K);
    // int QWIN = p.QWIN;

    // bool CALC_PI = p.CALC_PI;
    // int PI_WIN = p.PI_WIN;

    //TODON
    char PI_WIN_str[50];
    snprintf(PI_WIN_str, 50, "%d", p.PI_WIN);


    //DEBUG::: cout<<  CALC_XPNSL << " " << CALC_IHS << " " << CALC_XP << " " << SINGLE_EHH << " " << CALC_PI << " " << CALC_NSL << " " << CALC_SOFT << endl;
    
    //     if (CALC_XPNSL + CALC_IHS + CALC_XP + SINGLE_EHH + CALC_PI + CALC_NSL + CALC_SOFT != 1)
    // {
    //     cerr << "ERROR: Must specify one and only one of \n\tEHH (" << ARG_EHH
    //          << ")\n\tiHS (" << ARG_IHS
    //          << ")\n\tXP-EHH (" << ARG_XP
    //          << ")\n\tPI (" << ARG_PI
    //          << ")\n\tnSL (" << ARG_NSL
    //          << ")\n\tXP-nSL (" << ARG_XPNSL
    //          << ")\n\tiHH12 (" << ARG_SOFT
    //          << ")\n";
    //     return 1;
    // }

        if (p.CALC_XPNSL + p.CALC_IHS + p.CALC_XP + p.SINGLE_EHH + p.CALC_PI + p.CALC_NSL + p.CALC_SOFT + p.SINGLE_EHH12 + p.CALC_EHHS < 1)
    {
        // cerr << "ERROR: Must specify one of \n\tEHH (" << ARG_EHH
        //      << ")\n\tiHS (" << ARG_IHS
        //      << ")\n\tXP-EHH (" << ARG_XP
        //      << ")\n\tPI (" << ARG_PI
        //      << ")\n\tnSL (" << ARG_NSL
        //      << ")\n\tXP-nSL (" << ARG_XPNSL
        //      << ")\n\tiHH12 (" << ARG_SOFT
        //      << ")\n";
        HANDLE_ERROR_NOLOG("Must specify one of \n\tEHH (" + ARG_EHH + ")\n\tiHS (" + ARG_IHS + ")\n\tXP-EHH (" + ARG_XP + ")\n\tPI (" + ARG_PI + ")\n\tnSL (" + ARG_NSL + ")\n\tXP-nSL (" + ARG_XPNSL + ")\n\tiHH12 (" + ARG_SOFT + ")\n\tEHH12 (" + ARG_EHH12 + ")\n");
    }

    if (p.CALC_XPNSL + p.CALC_IHS + p.CALC_XP + p.SINGLE_EHH + p.CALC_PI + p.CALC_NSL + p.CALC_SOFT + p.SINGLE_EHH12> 1)
    {
        cerr<<"WARNING: Running multiple statistics at once. Make sure parameters are consistent across runs.\n";
        cerr<<"===="<<endl;
        p.MULTI_MAF = true;
    }

    if (p.WRITE_DETAILED_IHS && !p.CALC_IHS) {
        throw runtime_error("The flag " + ARG_IHS_DETAILED + " must be used with " + ARG_IHS + " \n");
    }

    /*
        if (SINGLE_EHH && CALC_XP)
        {
            cerr << "Single query with XP-EHH is not yet available.\n";
            return 1;
        }
    */

    if (p.ALGORITHM != "classic" && p.ALGORITHM != "pbwt") {
        HANDLE_ERROR_NOLOG(ARG_ALGORITHM + " must be classic or pbwt (found " + p.ALGORITHM + ").");
    }
    if (p.ALGORITHM == "pbwt") {
        const string no = ARG_ALGORITHM + " pbwt does not support ";
        // both options are hidden and unfinished
        if (p.MULTI_CHR) HANDLE_ERROR_NOLOG(no + ARG_MULTI_CHR + ".");
        if (p.CALC_EHHS) HANDLE_ERROR_NOLOG(no + ARG_EHHS + ".");
        if (p.CALC_IHS && p.UNPHASED) HANDLE_ERROR_NOLOG(no + ARG_IHS + " " + ARG_UNPHASED + " yet.");
        if (p.CALC_NSL && p.UNPHASED) HANDLE_ERROR_NOLOG(no + ARG_NSL + " " + ARG_UNPHASED + " yet.");
        if (p.CALC_XP) HANDLE_ERROR_NOLOG(no + ARG_XP + " yet.");
        if (p.CALC_XPNSL) HANDLE_ERROR_NOLOG(no + ARG_XPNSL + " yet.");
        if (p.CALC_SOFT) HANDLE_ERROR_NOLOG(no + ARG_SOFT + " yet.");
    }

    if(p.MISSING_ALLOWED){
        HANDLE_ERROR_NOLOG("--missing flag is still under development, so it is disabled in this version.");
    }

    if (p.WAGH && p.UNPHASED){
        string error_msg = "--wagh and --unphased currently incompatible.\n\t\
        Consider --xpehh or --xpnsl with --unphased for two population selection statistics.\n";
        HANDLE_ERROR_NOLOG(error_msg);
    }

    if (p.CALC_PI && p.UNPHASED){
        HANDLE_ERROR_NOLOG("--pi and --unphased currently incompatible.");
    }

    if (p.CALC_SOFT && p.UNPHASED){
        HANDLE_ERROR_NOLOG("--ihh12 and --unphased currently incompatible.");
    }
    if (p.numThreads < 1)
    {
        HANDLE_ERROR_NOLOG("Must run with one or more threads.");
    }
    if (p.SCALE_PARAMETER < 1)
    {
        HANDLE_ERROR_NOLOG("Scale parameter must be positive.");
    }
    if (p.MAX_GAP < 1)
    {
        HANDLE_ERROR_NOLOG("Max gap parameter must be positive.");
    }
    if (p.EHH_CUTOFF <= 0 || p.EHH_CUTOFF >= 1)
    {
        HANDLE_ERROR_NOLOG("EHH cut off must be > 0 and < 1.");
    }
    // U5: range checks (also applied to every --multi-param set)
    if (p.MAF < 0 || p.MAF > 0.5)
    {
        HANDLE_ERROR_NOLOG(ARG_MAF + " must be between 0 and 0.5 (found " + to_string(p.MAF) + ").");
    }
    if (p.CALC_PI && p.PI_WIN < 1)
    {
        HANDLE_ERROR_NOLOG(ARG_PI_WIN + " must be a positive number of base pairs.");
    }
    if (p.QWIN < 1)
    {
        HANDLE_ERROR_NOLOG(ARG_QWIN + " must be positive.");
    }
    if (p.TPED)
    {
        if ((!p.CALC_XP && !p.CALC_XPNSL) && p.tpedFilename2.compare(DEFAULT_FILENAME_POP2_TPED) != 0)
        {
            HANDLE_ERROR_NOLOG("You are not calculating XP stats but have given a second data file (" + p.tpedFilename2 + ").");
        }
    }
    else if (p.VCF) {
        if ((!p.CALC_XP && !p.CALC_XPNSL) && p.vcfFilename2.compare(DEFAULT_FILENAME_POP2_VCF) != 0)
        {
            HANDLE_ERROR_NOLOG("You are not calculating XP stats but have given a second data file (" + p.vcfFilename2 + ").");
        }

        // U6: a map is needed whenever a statistic other than nSL/XP-nSL is
        // requested (3.0.1 skipped the check if --nsl was present, so
        // --ihs --nsl without a map computed iHS on physical distance)
        const bool NEEDS_MAP = p.CALC_IHS || p.CALC_XP || p.CALC_SOFT || p.SINGLE_EHH || p.SINGLE_EHH12 || p.CALC_PI;
        if (NEEDS_MAP && (p.mapFilename.compare(DEFAULT_FILENAME_MAP) == 0 && !p.USE_PMAP)) {
            HANDLE_ERROR_NOLOG("Must also provide a mapfile (" + ARG_FILENAME_MAP + ") or use " + ARG_PMAP
                               + "; only " + ARG_NSL + " and " + ARG_XPNSL + " run without one.");
        }
    }
    else if(p.THAP)
    {
        if ((!p.CALC_XP && !p.CALC_XPNSL) && p.thapFilename2.compare(DEFAULT_FILENAME_POP2_THAP) != 0)
        {
            HANDLE_ERROR_NOLOG("You are not calculating XP stats but have given a second data file (" + p.thapFilename2 + ").");
        }
        if (p.mapFilename.compare(DEFAULT_FILENAME_MAP) == 0) {
            HANDLE_ERROR_NOLOG("Must also provide a mapfile.");
        }
    }else{
        if ((!p.CALC_XP && !p.CALC_XPNSL) && p.hapFilename2.compare(DEFAULT_FILENAME_POP2) != 0)
        {
            HANDLE_ERROR_NOLOG("You are not calculating XP stats but have given a second data file (" + p.hapFilename2 + ").");
        }
        if (p.mapFilename.compare(DEFAULT_FILENAME_MAP) == 0) {
            HANDLE_ERROR_NOLOG("Must also provide a mapfile.");
        }
    }
    // if (EHH1K < 1)
    // {
    //     cerr << "ERROR: EHH1K must be > 0.\n";
    //     return 1;
    // }

    if (p.PI_WIN < 1)
    {
        HANDLE_ERROR_NOLOG("pi window must be > 0.");
    }

    if (p.CALC_EHHS && p.EHHS_RANGES.compare(DEFAULT_EHHS) == 0) {
        HANDLE_ERROR_NOLOG("Must provide a range for --ehhs flag.");
    }

    if (p.CALC_EHHS && !p.CALC_IHS && !p.CALC_NSL) {
        HANDLE_ERROR_NOLOG("The --ehhs flag requires either the --ihs or --nsl flag to be set.\n");
    }


    // if(p.CALC_EHHS && (p.CALC_IHS || p.C){
    //     HANDLE_ERROR_NOLOG("Cannot use --ehhs with --ihh12 flag. Please remove --ihh12 flag.");
    // }
    //check that either ihs or nsl flag or both are set, otherwise say ehhs only works with ihs or nsl



    // if (p.MULTI_CHR && !p.VCF)
    // {
    //     throw runtime_error("--multi-chr flag only works with VCF files.\n");
    // }

    //check that string is comma-separated list
    // string CHR_LIST = p.CHR_LIST;
    // if (CHR_LIST.length()==0)
    // {
    //     cerr << "ERROR: you must provide a comma-separated list after --chr flag. \n";
    //     return 1;
    // }

    // if (p.MULTI_PARAMS && p.jsonFilename.compare(DEFAULT_MULTI_PARAMS) == 0) {
    //     throw runtime_error("Must provide a JSON file.\n");
    // }
    
    // if(p.SKIP){
    //     cerr << "WARNING: " << ARG_SKIP << " is now on by dafault.  This flag no longer has a function.\n";
    // }


    // if(params.getBoolFlag(ARG_SKIP)){
    //     cerr << "WARNING: " << ARG_SKIP << " is now on by dafault.  This flag no longer has a function.\n";
    // }
    //return 0;
}

void jsonParse(param_main &base_p, vector<param_main> &multi_params){
    // B39: a malformed file, a value of the wrong type or an unknown key is
    // reported as an error naming the file and the parameter set (3.0.1 let
    // nlohmann exceptions escape: exit 134, or ignored unknown keys).
    std::ifstream inputFile(base_p.jsonFilename);

    if (!inputFile.is_open()) {
        HANDLE_ERROR_NOLOG("Failed to open json file " + base_p.jsonFilename + " containing parameters.");
    }

    const string &F = base_p.jsonFilename;
    nlohmann::json data;
    try {
        inputFile >> data;
    } catch (const nlohmann::json::exception &e) {
        throw runtime_error("Could not parse " + ARG_MULTI_PARAMS + " file " + F + ": " + e.what());
    }
    inputFile.close();

    if (!data.is_object() || !data.contains("params") || !data["params"].is_array() || data["params"].empty()) {
        throw runtime_error(ARG_MULTI_PARAMS + " file " + F + " must be an object with a non-empty \"params\" array.");
    }

    const string MAX_EXTEND = ARG_MAX_EXTEND.substr(2);
    const string MAF = ARG_MAF.substr(2);
    const string MAX_EXTEND_NSL = ARG_MAX_EXTEND_NSL.substr(2);
    const string CUTOFF = ARG_CUTOFF.substr(2);
    const string ALGORITHM = ARG_ALGORITHM.substr(2);
    const string allowed = MAF + ", " + CUTOFF + ", " + MAX_EXTEND + ", " + MAX_EXTEND_NSL + ", " + ALGORITHM;

    size_t idx = 0;
    for (const auto& param : data["params"]) {
        const string where = F + " params[" + to_string(idx) + "]";
        if (!param.is_object()) throw runtime_error(where + " is not an object.");
        for (auto it = param.begin(); it != param.end(); ++it) {
            const string &key = it.key();
            const auto &v = it.value();
            if (key == MAF || key == CUTOFF) {
                if (!v.is_number()) throw runtime_error(where + ": \"" + key + "\" must be a number.");
            } else if (key == MAX_EXTEND || key == MAX_EXTEND_NSL) {
                if (!v.is_number_integer()) throw runtime_error(where + ": \"" + key + "\" must be an integer.");
            } else if (key == ALGORITHM) {
                if (!v.is_string()) throw runtime_error(where + ": \"" + key + "\" must be a string.");
            } else {
                throw runtime_error(where + ": unknown key \"" + key + "\" (allowed: " + allowed + ").");
            }
        }

        param_main p(base_p); // make a copy of the base parameters
        if (param.contains(MAF)) p.MAF = param[MAF].get<double>();
        if (param.contains(MAX_EXTEND)) p.MAX_EXTEND = param[MAX_EXTEND].get<int>();
        if (param.contains(MAX_EXTEND_NSL)) p.MAX_EXTEND_NSL = param[MAX_EXTEND_NSL].get<int>();
        if (param.contains(ALGORITHM)) p.ALGORITHM = param[ALGORITHM].get<string>();
        if (param.contains(CUTOFF)) p.EHH_CUTOFF = param[CUTOFF].get<double>();
        checkParameters(p);
        multi_params.push_back(p);
        idx++;
    }
}
