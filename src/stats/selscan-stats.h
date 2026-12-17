#ifndef __SELSCAN_STATS_H__
#define __SELSCAN_STATS_H__

#include <time.h>
#include <thread>
#include "../binom.h"
#include "groupsplit.h"
#include "../selscan-data.h"
#include "../pbwt/pbwt_scan.h"
#include <assert.h>
#include <cstring>

// #ifdef __APPLE__
// #include <TargetConditionals.h>
// #if TARGET_OS_MAC
//     #define IS_MACOS
//     #include "../../../../../../Applications/Xcode.app/Contents/Developer/Platforms/MacOSX.platform/Developer/SDKs/MacOSX.sdk/usr/include/pthread/pthread.h"
// #endif
// #endif

#define SKIP_LOCUS_VALUE -9999

/// @brief Class to hold common stuff required to compute all statistics for selscan
class SelscanStats {
    protected:
        bool inline skipLocus(pair<double, double> p){
            return (p.first == SKIP_LOCUS_VALUE || p.second == SKIP_LOCUS_VALUE );
        }

        bool inline skipLocus(double p){
            return p == SKIP_LOCUS_VALUE;
        }

        pair<double, double> inline skipLocusPair(){
            return make_pair(SKIP_LOCUS_VALUE,SKIP_LOCUS_VALUE);
        }
        int inline skipLocusInt(){
            return SKIP_LOCUS_VALUE;
        }

        double inline skipLocusDouble(){
            return SKIP_LOCUS_VALUE;
        }

    public:
        const std::unique_ptr<HapMap>& hm;
        const param_main p;
        ofstream* flog;
        // Set by init_global_fout(). EHH and EHH12 write one file per query
        // and never call it, so it must start null: the destructor used to
        // close it unconditionally, and every --ehh/--ehh12 run segfaulted
        // after writing its output.
        ofstream* fout = nullptr;
        ofstream fout_obj;

        int numThreads;

    // Windows does not allow backslash or / : * ? " < > | in file names, and NTFS
    // writes "name:rest" to a hidden stream of "name", so a locus ID such as
    // chr1:29243 gave an empty-looking file. On Windows these characters
    // become '_' in the per-locus --ehh/--ehh12 file name, and the log
    // records the name used. Other platforms keep the ID as given.
    string fileSafe(const string &query){
#ifdef _WIN32
        string safe = query;
        for (char &c : safe) if (strchr("\\/:*?\"<>|", c)) c = '_';
        if (safe != query) (*flog) << "Locus " << query << ": output file name uses " << safe << ".\n";
        return safe;
#else
        return query;
#endif
    }

    string get_filename_base(string statname, string queryfile =""){
        string outFilename = p.outFilename + "." + statname;
        if(statname == "pi"){
            outFilename += "." + to_string(p.PI_WIN) + "bp";
            //else if (p.CALC_PI) p.outFilename += ".pi." + string(PI_WIN_str) + "bp";
        }
        if(statname == "ehh" && p.SINGLE_EHH) outFilename += "." + fileSafe(queryfile);
        if(statname == "ehh12" && p.SINGLE_EHH12) outFilename += "." + fileSafe(queryfile);
        if (p.ALT) outFilename += ".alt";
        return outFilename;
    }

    // void init_multi(){
    //     //open multiple filestream for all item in chrlist
    //     ofstream* fouts[hm->mapData->chr_list.size()];
    //     for (const auto& [chr, i] : hm->mapData->chr_list){
    //         cout<<chr<<" " <<i<<endl;
    //         string filename = get_filename_base("ihs") + "." + chr ;
    //         fouts[i] = new ofstream(filename);
    //     }
    // }

    void init_global_fout(string statname, string querylist=""){
        string outFilename = get_filename_base(statname, querylist);
        fout_obj.open(outFilename+".out");
        fout = &fout_obj;

        // (*flog) << "\nv" + VERSION + "\nCalculating ";
        // if (statname == "ihs") (*flog) << " iHS.\n";
        // else if (statname == "nsl") (*flog) << " nSL.\n";
        // else if (statname == "xpnsl") (*flog) << " XP-nSL.\n";
        // else if (statname == "xpehh") (*flog) << " XP-EHH.\n";
        // else if (statname == "ehh") (*flog) << " EHH.\n";
        // else if (statname == "pi") (*flog) << " PI.\n";
        // else if (statname == "ihh12") (*flog) << " iHH12.\n";

        LOG("\nv" + VERSION + "\nCalculating " + (
            statname == "ihs"    ? "iHS." :
            statname == "nsl"    ? "nSL." :
            statname == "xpnsl"  ? "XP-nSL." :
            statname == "xpehh"  ? "XP-EHH." :
            statname == "ehh"    ? "EHH." :
            statname == "pi"     ? "PI." :
            statname == "ihh12"  ? "iHH12." :
            statname == "ehh12"    ? "EHH12." :
            "Unknown statistic."
        ));
        LOG("=====");

        if (p.TPED)
        {
            LOG("Input (TPED) filename: " << p.tpedFilename);
            if (p.CALC_XP || p.CALC_XPNSL) LOG("Reference input (TPED) filename: " << p.tpedFilename2 );
        }
        else if (p.VCF) {
            LOG("Input (VCF) filename: " << p.vcfFilename);
            if (p.CALC_XP || p.CALC_XPNSL) LOG("Reference input (VCF) filename: " << p.vcfFilename2 );
            LOG("Map filename: " << p.mapFilename);
        }
        else if (p.THAP) {
            LOG("Input (transposed hap) filename: " << p.thapFilename);
            if (p.CALC_XP || p.CALC_XPNSL) LOG("Reference input(transposed hap) filename: " << p.thapFilename2 );
            LOG("Map filename: " << p.mapFilename);
        }
        else {
            LOG("Input hap filename: " << p.hapFilename);
            if (p.CALC_XP || p.CALC_XPNSL) LOG("Reference input hap filename: " << p.hapFilename2);
            LOG("Map filename: " << p.mapFilename);
        }


        LOG("Output file: " + p.outFilename);

        
        // PI always uses the classic code (runStat prints a note)
        LOG("Algorithm: " + (statname == "pi" ? string("classic") : p.ALGORITHM));
        if (p.ALGORITHM == "pbwt" && statname != "pi") LOG(PBWT_CITATION);
        LOG("Threads: " + std::to_string(p.numThreads));
        LOG("Scale parameter: " + std::to_string(p.SCALE_PARAMETER));
        LOG("Max gap parameter: " + std::to_string(p.MAX_GAP));
        LOG("EHH cutoff value: " << (p.EHH_CUTOFF));
        LOG("Minimum MAF cutoff: " << (p.MAF));

        LOG("Phased: " + std::string(p.UNPHASED ? "no" : "yes"));
        LOG("Alt flag set: " + std::string(p.ALT ? "yes" : "no"));


        // (*flog) << "Output file: " << p.outFilename << "\n";
        // (*flog) << "Threads: " << p.numThreads << "\n";
        // (*flog) << "Scale parameter: " << p.SCALE_PARAMETER << "\n";
        // (*flog) << "Max gap parameter: " << p.MAX_GAP << "\n";
        // (*flog) << "EHH cutoff value: " << p.EHH_CUTOFF << "\n";
        //         (*flog) << "Minimum maf cutoff: " << p.MAF << "\n";
        //         (*flog) << "Phased: ";
        //         if(p.UNPHASED) (*flog) << "no\n";
        //         else (*flog) << "yes\n";
        //         (*flog) << "Alt flag set: ";
        //         if (p.ALT) (*flog) << "yes\n";
        //         else (*flog) << "no\n";

        //(*flog) << "Missing value: " << p.MISSING_ALLOWED << "\n";


  

        (*flog).flush();
        
    }
        
        //SelscanStats(const std::unique_ptr<HapMap>& hm, param_main& p,  ofstream* flog,  ofstream* fout): hm(hm), p(p){
        SelscanStats(const std::unique_ptr<HapMap>& hm, param_main& p): hm(hm), p(p){
            this->numThreads = p.numThreads;
            string outFilename = p.outFilename;
            this->flog = hm->flog;
        }

        ~SelscanStats(){
            if (fout) fout->close();
            //flog->close();
        }
        

        // --- shared by the statistics that can use --algorithm pbwt ---

        /// The sites haplotypes are extended over. filterMaf leaves out the
        /// low-MAF sites that the loader kept for another statistic.
        std::vector<pbwt::SiteInfo> pbwtSites(bool filterMaf){
            std::vector<pbwt::SiteInfo> sites;
            for (int i = 0; i < hm->mapData->nloci; i++){
                if (filterMaf && p.MULTI_MAF && p.SKIP && hm->hapData->below_maf(i, p.MAF)) continue;
                const MapEntry &m = hm->mapData->mapEntries[i];
                sites.push_back({i, m.physicalPos, m.geneticPos});
            }
            return sites;
        }

        struct PbwtScan { std::vector<pbwt::CoreResult> down, up; };

        /// Extends every core both ways. siteCount is true for nSL and XP-nSL:
        /// distances and max_extend then count sites.
        PbwtScan pbwtScan(pbwt::Kind kind, bool siteCount, int max_extend, bool filterMaf, const std::vector<char> &isCore){
            const pbwt::AxisOptions axis = {p.SCALE_PARAMETER, p.MAX_GAP, siteCount, siteCount, max_extend};
            std::atomic<int> progress(0);
            const pbwt::ScanOptions opt = {kind, siteCount, p.ALT, p.WAGH, p.TRUNC, p.EHH_CUTOFF, numThreads, &progress};
            const std::vector<pbwt::SiteInfo> sites = pbwtSites(filterMaf);
            const HapData* pop2 = kind == pbwt::Kind::Cross ? hm->hapData2.get() : nullptr;
            std::thread bar(displayProgressBar, std::ref(progress), 2 * int(sites.size()));
            PbwtScan r;
            r.down = pbwt::scanDirection(*hm->hapData, pop2, pbwt::SweepAxis(sites, true, axis), isCore, opt);
            r.up = pbwt::scanDirection(*hm->hapData, pop2, pbwt::SweepAxis(sites, false, axis), isCore, opt);
            bar.join();
            return r;
        }

        static bool scored(const pbwt::CoreResult &r){
            return r.stop == pbwt::Stop::Ok || r.stop == pbwt::Stop::EdgeTruncated;
        }

        /// Logs why an extension failed or was cut short, in the words of the
        /// classic kernels. Those of XP-EHH and XP-nSL (cross) word the
        /// chromosome-edge warning differently.
        void logStop(int locus, const pbwt::CoreResult &r, bool cross = false){
            const MapEntry &m = hm->mapData->mapEntries[locus];
            if (r.stop == pbwt::Stop::Gap){
                (*flog) << "WARNING: Reached a gap of " << r.gapBp << "bp > " << p.MAX_GAP
                        << "bp. Skipping calculation at position " << m.physicalPos << " id: " << m.locusName << "\n";
            }else if (cross && (r.stop == pbwt::Stop::Edge || r.stop == pbwt::Stop::EdgeTruncated)){
                (*flog) << "WARNING: Reached chromosome edge before EHH decayed below " << p.EHH_CUTOFF << ".";
                if (!p.TRUNC) (*flog) << " Skipping calculation at position " << m.physicalPos << " id: " << m.locusName;
                (*flog) << "\n";
            }else if (r.stop == pbwt::Stop::Edge || r.stop == pbwt::Stop::EdgeTruncated){
                (*flog) << "WARNING: Reached chromosome edge before EHH decayed below " << p.EHH_CUTOFF << ". position: "
                        << m.physicalPos << " id: " << m.locusName << (p.TRUNC ? "" : " Skipping calculation.") << "\n";
            }
        }

        double static readTimer() {
            return clock() / (double) CLOCKS_PER_SEC;
        }
        
        inline double square_alt(int n){
            return double(n) * n; // int n*n overflows above 46,340 haplotypes (B41)
        }

        // Homozygosity term for a group of n haplotypes: 2*C(n,2) = n(n-1)
        // (binomial EHH), or n^2 under --alt, whose EHH is the sum of squared
        // haplotype frequencies (n_i/N)^2. 2.1-3.0.1 returned C(n,2)+n =
        // n(n+1)/2 under --alt, and 0 for a singleton, which gives neither
        // definition (B9).
        inline double twice_num_pair_or_square(int n, bool alt){
            if(alt){
                return double(n) * n;
            }
            if(n < 2){
                return 0;
            }
            return double(n) * (n - 1);   // exact; 2*nCk(n,2) via lgamma was off above 59,092 (B40)
        }

        inline long double twice_num_pair(int n){
            if(n < 2){
                return 0;
            }
            return double(n) * (n - 1);   // exact; 2*nCk(n,2) via lgamma was off above 59,092 (B40)
        }

        inline double num_pair(int n){
            if(n < 2){
                return 0;
            }
            return double(n) * (n - 1) / 2;   // exact (B40)
        }


        // double geneticDistance_from_core(int currentLocus, int core, bool downstream){
        //     double distance;
        //     if(downstream){
        //         distance =  hm->mapData->mapEntries[core].geneticPos - hm->mapData->mapEntries[currentLocus].geneticPos;
        //     }else{
        //         distance = hm->mapData->mapEntries[currentLocus].geneticPos - hm->mapData->mapEntries[core].geneticPos;
        //     }

        //     // this should not happen as we already did integrity check previously
        //     if (distance < 0)
        //     {
        //         // cout<<"Distance: current: core: isLeft:"<<distance<<" "<<currentLocus<<" "<<core<<" "<<downstream<<"\n";
        //         // std::cerr << "ERROR: physical position not in ascending order.\n"; 
        //         // throw 0;

        //         HANDLE_ERROR("genetic position not in ascending order.");
        //     }
        //     return distance;
        // }

        // double physicalDistance_from_core(int currentLocus, int core, bool downstream){
        //     int distance;
        //     if(downstream){
        //         distance =  hm->mapData->mapEntries[core].physicalPos - hm->mapData->mapEntries[currentLocus].physicalPos;
        //     }else{
        //         distance = hm->mapData->mapEntries[currentLocus].physicalPos - hm->mapData->mapEntries[core].physicalPos;
        //     }

        //     // this should not happen as we already did integrity check previously
        //     if (distance < 0)
        //     {
        //         cout<<"Distance: current: core: isLeft:"<<distance<<" "<<currentLocus<<" "<<core<<" "<<downstream<<"\n";
        //         std::cerr << "ERROR: physical position not in ascending order.\n"; 
        //         throw 0;
        //     }
        //     return distance;
        // }

        /// @brief Compute physical distance between currentLocus and previous one
        int physicalDistance(int currentLocus, int prevLocus, bool downstream){
            double distance;
            if(downstream){
                if(currentLocus+1> hm->hapData->nloci-1){
                    cout<<"currentLocus: "<<currentLocus<< " " << currentLocus+1 << " " << hm->hapData->nloci-1 << "\n";
                    HANDLE_ERROR("invalid locus");
                }
                //distance =   double(hm->mapData->mapEntries[currentLocus+1].physicalPos - hm->mapData->mapEntries[currentLocus].physicalPos);
                distance =   (hm->mapData->mapEntries[prevLocus].physicalPos - hm->mapData->mapEntries[currentLocus].physicalPos);
            }else{
                if(currentLocus-1<0){
                    cout<<"currentLocus: "<<currentLocus<< " " << currentLocus+1 << " " << hm->hapData->nloci-1 << "\n";

                    HANDLE_ERROR("invalid locus");
                }
                //distance =  double(hm->mapData->mapEntries[currentLocus].physicalPos - hm->mapData->mapEntries[currentLocus-1].physicalPos);
                distance =  (hm->mapData->mapEntries[currentLocus].physicalPos - hm->mapData->mapEntries[prevLocus].physicalPos);
            }

            // this should not happen as we already did integrity check previously
            if (distance < 0)
            {
                // cout<<"Distance: "<<distance<<" "<<currentLocus<<" "<<downstream<<"\n";
                // std::cerr << "ERROR: physical position not in ascending order.\n"; 
                // throw 0;
                cout<<"Distance: "<<distance<<" "<<currentLocus<<" " << prevLocus<<" " <<downstream<<"\n";
                HANDLE_ERROR("physical position not in ascending order.");
                // "<<"distance: "<<distance<<" locus: "<<currentLocus <<" "<<" downstream: "<<downstream);
            }
            return distance;
        }


        /// @brief Compute snp distance between currentLocus and previous one
        double snpDistance(int currentLocus, int prevLocus, bool downstream){
            //return 1.0; // if only retained snps are used
            double distance;
            if(downstream){
                if(currentLocus+1> hm->hapData->nloci-1){
                    HANDLE_ERROR("invalid locus");
                }
                //distance =   double(hm->mapData->mapEntries[currentLocus+1].locId - hm->mapData->mapEntries[currentLocus].locId);
                distance =   double(hm->mapData->mapEntries[prevLocus].locId - hm->mapData->mapEntries[currentLocus].locId);
            }else{
                if(currentLocus-1<0){
                    HANDLE_ERROR("invalid locus");
                }
                //distance =  double(hm->mapData->mapEntries[currentLocus].locId - hm->mapData->mapEntries[currentLocus-1].locId);
                distance =  double(hm->mapData->mapEntries[currentLocus].locId - hm->mapData->mapEntries[prevLocus].locId);
            }

            if (distance < 0) // this should not happen as we already did integrity check previously
            {
                cout<<"Distance: "<<distance<<" "<<currentLocus<<" " << prevLocus<<" " <<downstream<<"\n";
                cout<<hm->mapData->mapEntries[currentLocus].locId<<endl;
                cout<<hm->mapData->mapEntries[prevLocus].locId<<endl;
                HANDLE_ERROR("snp id not in ascending order.");
            }

            // if(distance != 1){
            //     cerr<<"Distance: "<<distance<<" "<<currentLocus<<" " << prevLocus<<" " <<downstream<<"\n";
            //     cerr<<hm->mapData->mapEntries[currentLocus].locId<<endl;
            //     cerr<<hm->mapData->mapEntries[prevLocus].locId<<endl;

            //     hm->mapData->print(10);
            // }
            // assert(distance == 1);
            return distance;
        }
            
        /// @brief Compute genetic distance between currentLocus and previous one    
        double geneticDistance(int currentLocus, int prevLocus, bool downstream){
            double distance;
            if(downstream){
                //distance =  double(hm->mapData->mapEntries[currentLocus+1].geneticPos - hm->mapData->mapEntries[currentLocus].geneticPos);
                distance =  double(hm->mapData->mapEntries[prevLocus].geneticPos - hm->mapData->mapEntries[currentLocus].geneticPos);
            }else{
                //distance = double(hm->mapData->mapEntries[currentLocus].geneticPos - hm->mapData->mapEntries[currentLocus-1].geneticPos);
                distance = double(hm->mapData->mapEntries[currentLocus].geneticPos - hm->mapData->mapEntries[prevLocus].geneticPos);
            }

            if (distance < 0) // this should not happen as we already did integrity check previously
            {
                HANDLE_ERROR("genetic position not in ascending order.");
            }
            return distance;
        }


        /// @brief Display progress bar
        void static displayProgressBar(std::atomic<int>& current, int total) {
            int barWidth = 70;  // Width of the progress bar
            while (current < total) {
                std::cout << "[";
                int pos = barWidth * current / total;
                for (int i = 0; i < barWidth; ++i) {
                    if (i < pos) std::cout << "=";
                    else if (i == pos) std::cout << ">";
                    else std::cout << " ";
                }
                std::cout << "] " << int(current * 100.0 / total) << " % (" << current << "/" << total << ")\r";
                std::cout.flush();
                std::this_thread::sleep_for(std::chrono::milliseconds(100));  // Update interval
            }
            // Final display to complete the progress bar at 100%
            std::cout << "[";
            for (int i = 0; i < barWidth; ++i) {
                std::cout << "=";
            }
            std::cout << "] 100 % (" << total << "/" << total << ")" << std::endl;
        }

        bool nextLocOutOfBounds(int locus, bool downstream){
            if(downstream){ 
                if(locus-1 < 0){
                    return true;
                }
            }else{
                if(locus+1 >= hm->hapData->nloci){
                    return true;
                }
            }

            if(p.MULTI_CHR){
                if(downstream){
                    if(hm->mapData->mapEntries[locus-1].chr != hm->mapData->mapEntries[locus].chr){
                        return true;
                    }
                }else{
                    if(hm->mapData->mapEntries[locus+1].chr != hm->mapData->mapEntries[locus].chr){
                        return true;
                    }
                }
            }
            
            return false;
        }

        

        // // hm->p.MULTI_CHR
        // int getChrIdxFromLoc(int locus){
        //     return hm->mapData->chr_list[hm->mapData->mapEntries[locus].chr];
        // }


        inline MyBitset* get_all_1s(int locus, bool downstream){
            if(p.benchmark_flag == "XOR" && !p.UNPHASED){
                return hm->hapData->hapEntries[locus].xorbitset;
                MyBitset* v2p = downstream? hm->hapData->hapEntries[locus+1].xorbitset : hm->hapData->hapEntries[locus].xorbitset;
                if( (hm->hapData->hapEntries[locus].hapbitset->num_1s < v2p->num_1s && locus!=hm->hapData->nhaps-1)){ // ensure that in boundary we don't do any xor calculation
                    return v2p;
                }       
            }
            return hm->hapData->hapEntries[locus].hapbitset;
        }

        inline MyBitset* get_all_1s_pop2(int locus, bool downstream){
            if(p.benchmark_flag == "XOR" && !p.UNPHASED){
                return hm->hapData2->hapEntries[locus].xorbitset;
                MyBitset* v2p = downstream? hm->hapData2->hapEntries[locus+1].xorbitset : hm->hapData2->hapEntries[locus].xorbitset;
                if( (hm->hapData2->hapEntries[locus].hapbitset->num_1s < v2p->num_1s && locus!=hm->hapData2->nhaps-1)){ // ensure that in boundary we don't do any xor calculation
                    return v2p;
                }       
            }
            return hm->hapData2->hapEntries[locus].hapbitset;
        }

        inline MyBitset* get_all_1s(int locus){
            return hm->hapData->hapEntries[locus].hapbitset;
        }
        inline MyBitset* get_all_2s(int locus){
            return hm->hapData->hapEntries[locus].xorbitset;
        }

        inline MyBitset* get_all_1s_pop2(int locus){
            return hm->hapData2->hapEntries[locus].hapbitset;
        }
        inline MyBitset* get_all_2s_pop2(int locus){
            return hm->hapData2->hapEntries[locus].xorbitset;
        }
};

#endif