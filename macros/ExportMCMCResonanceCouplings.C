// Helper macro to export MCMC sample resonance couplings and parameters to JSON for cross-section evaluation
#include <TFile.h>
#include <TTree.h>
#include <TObjArray.h>
#include <TBranch.h>
#include <TLeaf.h>
#include <TString.h>
#include <iostream>
#include <fstream>
#include <vector>
#include <string>
#include <map>
#include <iomanip>

namespace {
    // Extract trailing numeric token from a resonance name (e.g. "f2_1525" -> "1525", "a2_1700" -> "1700").
    TString ExtractTrailingDigitsMCMC(const TString& name) {
        Ssiz_t end = name.Length();
        while (end > 0 && isdigit(name[end - 1])) --end;
        return (end < name.Length()) ? TString(name(end, name.Length() - end)) : TString("");
    }

    // Dynamically locate MD_shared_<model>_<field>[1|2] branch for any resonance name.
    TString FindSharedBranchMCMC(TTree* t, const TString& res, const char* field,
                                 TString& outModel, int& outSlot) {
        outModel = res;
        outSlot = 0;

        TString exact = Form("MD_shared_%s_%s", res.Data(), field);
        if (t->GetLeaf(exact)) return exact;

        for (int idx = 1; idx <= 2; ++idx) {
            TString numbered = Form("MD_shared_%s_%s%d", res.Data(), field, idx);
            if (t->GetLeaf(numbered)) {
                outSlot = idx;
                return numbered;
            }
        }

        TString resDigits = ExtractTrailingDigitsMCMC(res);
        TString fieldTag = Form("_%s", field);
        TObjArray* branches = t->GetListOfBranches();
        TString fallbackBranch = "";
        TString fallbackModel = res;
        int fallbackSlot = 0;

        for (int i = 0; i < branches->GetEntries(); ++i) {
            TString bName = branches->At(i)->GetName();
            if (!bName.BeginsWith("MD_shared_") || bName.EndsWith("_error")) continue;

            int slot = 0;
            TString stripped = bName;
            stripped.Remove(0, 10);
            if (stripped.EndsWith(fieldTag + "1")) {
                slot = 1;
                stripped.Resize(stripped.Length() - fieldTag.Length() - 1);
            } else if (stripped.EndsWith(fieldTag + "2")) {
                slot = 2;
                stripped.Resize(stripped.Length() - fieldTag.Length() - 1);
            } else if (stripped.EndsWith(fieldTag)) {
                slot = 0;
                stripped.Resize(stripped.Length() - fieldTag.Length());
            } else {
                continue;
            }

            if (stripped == res) {
                outModel = stripped;
                outSlot = slot;
                return bName;
            }

            if (slot > 0 && !resDigits.IsNull() && stripped.Contains(resDigits)) {
                int lastUnderscore = stripped.Last('_');
                TString lastToken = (lastUnderscore >= 0) ? TString(stripped(lastUnderscore + 1, stripped.Length() - lastUnderscore - 1)) : TString("");
                int matchesSlot = 0;
                if (slot == 2 && lastToken == resDigits) matchesSlot = 1;
                else if (slot == 1 && lastToken != resDigits) matchesSlot = 1;
                if (matchesSlot) {
                    outModel = stripped;
                    outSlot = slot;
                    return bName;
                }
                if (fallbackBranch.IsNull()) {
                    fallbackBranch = bName;
                    fallbackModel = stripped;
                    fallbackSlot = slot;
                }
            } else if (slot == 2 && res.BeginsWith("res2") && fallbackBranch.IsNull()) {
                fallbackBranch = bName;
                fallbackModel = stripped;
                fallbackSlot = slot;
            } else if (slot == 1 && res.BeginsWith("res1") && fallbackBranch.IsNull()) {
                fallbackBranch = bName;
                fallbackModel = stripped;
                fallbackSlot = slot;
            }
        }

        if (!fallbackBranch.IsNull()) {
            outModel = fallbackModel;
            outSlot = fallbackSlot;
        }
        return fallbackBranch;
    }
}

void ExportMCMCResonanceCouplings(
    const char* rootFilePath,
    const char* resonanceName,
    const char* outJsonPath,
    const char* preferredTreeName = "mcmc_params"
) {
    TFile* f = TFile::Open(rootFilePath, "READ");
    if (!f || f->IsZombie()) {
        std::cerr << "Error: cannot open ROOT file " << rootFilePath << std::endl;
        if (f) delete f;
        return;
    }

    TTree* t = nullptr;
    if (preferredTreeName && strlen(preferredTreeName) > 0) {
        t = (TTree*)f->Get(preferredTreeName);
    }
    if (!t) t = (TTree*)f->Get("mcmc_params");
    if (!t) t = (TTree*)f->Get("mass_dependent_params");
    if (!t) t = (TTree*)f->Get("mcmc_result");
    if (!t) t = (TTree*)f->Get("central_params");
    if (!t) t = (TTree*)f->Get("all_params");

    if (!t) {
        std::cerr << "Error: no valid parameter tree found in " << rootFilePath << std::endl;
        f->Close();
        delete f;
        return;
    }

    Long64_t nEntries = t->GetEntries();
    if (nEntries <= 0) {
        std::cerr << "Error: tree '" << t->GetName() << "' has no entries in " << rootFilePath << std::endl;
        f->Close();
        delete f;
        return;
    }

    std::ofstream out(outJsonPath);
    if (!out.is_open()) {
        std::cerr << "Error: cannot open output file " << outJsonPath << std::endl;
        f->Close();
        delete f;
        return;
    }

    TString res(resonanceName);

    // Dynamically resolve Mass and Width branches
    TString matchedModel = res;
    int matchedSlot = 0;
    TString widthModel = res;
    int widthSlot = 0;

    TString massBranch = FindSharedBranchMCMC(t, res, "Mass", matchedModel, matchedSlot);
    TString widthBranch = FindSharedBranchMCMC(t, res, "Width", widthModel, widthSlot);

    bool hasMass = (!massBranch.IsNull() && t->GetLeaf(massBranch) != nullptr);
    bool hasWidth = (!widthBranch.IsNull() && t->GetLeaf(widthBranch) != nullptr);

    bool hasValid = (t->GetLeaf("isValid") != nullptr);
    bool hasAtLimit = (t->GetLeaf("atLimit") != nullptr);
    bool hasStatus = (t->GetLeaf("Status") != nullptr);
    bool hasChi2 = (t->GetLeaf("chi2") != nullptr);
    bool hasEntry = (t->GetLeaf("mcmc_entry") != nullptr);
    bool hasWeight = (t->GetLeaf("weight") != nullptr);

    // Identify coupling branches: MD_{wave}_{model}_k or _k1/_k2
    TObjArray* branches = t->GetListOfBranches();
    std::vector<std::string> waveNames;
    std::vector<TString> couplingBranches;
    std::vector<int> reflectivities;
    TString modelSuffix = Form("_%s", matchedModel.Data());
    TString resSuffix = Form("_%s", res.Data());

    for (int i = 0; i < branches->GetEntries(); ++i) {
        TString bName = branches->At(i)->GetName();
        if (bName.EndsWith("_error")) continue;
        if (!bName.BeginsWith("MD_")) continue;

        TString kSuffix = "";
        if (bName.EndsWith("_k") && matchedSlot == 0) {
            kSuffix = "_k";
        } else if (matchedSlot == 1 && bName.EndsWith("_k1")) {
            kSuffix = "_k1";
        } else if (matchedSlot == 2 && bName.EndsWith("_k2")) {
            kSuffix = "_k2";
        } else if (bName.EndsWith("_k")) {
            kSuffix = "_k";
        } else if (matchedSlot == 0 && bName.EndsWith("_k1")) {
            kSuffix = "_k1";
        }

        if (kSuffix.Length() == 0) continue;

        TString sub = bName;
        sub.ReplaceAll("MD_", "");
        sub.Resize(sub.Length() - kSuffix.Length());
        // Now sub is {wave}_{model}
        TString waveName = "";
        if (sub.EndsWith(resSuffix)) {
            waveName = sub;
            waveName.Resize(waveName.Length() - resSuffix.Length());
        } else if (sub.EndsWith(modelSuffix)) {
            waveName = sub;
            waveName.Resize(waveName.Length() - modelSuffix.Length());
        } else if (sub.BeginsWith("a_") || sub.BeginsWith("b_")) {
            waveName = sub;
        }

        if (waveName.Length() > 0) {
            int refl = 0;
            if (waveName.BeginsWith("a_")) refl = 1;
            else if (waveName.BeginsWith("b_")) refl = -1;

            waveNames.push_back(waveName.Data());
            couplingBranches.push_back(bName);
            reflectivities.push_back(refl);
        }
    }

    if (waveNames.empty()) {
        std::cerr << "Error: no coupling branches found for resonance '" << res.Data() << "' in tree '" << t->GetName() << "'" << std::endl;
        out.close();
        f->Close();
        delete f;
        return;
    }

    // Write JSON header
    out << "{\n";
    out << "  \"resonance\": \"" << res.Data() << "\",\n";
    out << "  \"tree_name\": \"" << t->GetName() << "\",\n";
    out << "  \"entries_count\": " << nEntries << ",\n";
    
    // Wave names
    out << "  \"waves\": [";
    for (size_t i = 0; i < waveNames.size(); ++i) {
        if (i > 0) out << ", ";
        out << "\"" << waveNames[i] << "\"";
    }
    out << "],\n";

    // Reflectivities
    out << "  \"reflectivities\": [";
    for (size_t i = 0; i < reflectivities.size(); ++i) {
        if (i > 0) out << ", ";
        out << reflectivities[i];
    }
    out << "],\n";

    // Columnar arrays for entry, is_valid, status, chi2, mass, width
    std::vector<Long64_t> vecEntries;
    std::vector<int> vecValid;
    std::vector<int> vecStatus;
    std::vector<double> vecChi2;
    std::vector<double> vecMass;
    std::vector<double> vecWidth;
    std::vector<double> vecWeights;
    std::map<std::string, std::vector<double>> mapCouplings;
    for (const auto& w : waveNames) {
        mapCouplings[w] = std::vector<double>();
    }

    for (Long64_t i = 0; i < nEntries; ++i) {
        t->GetEntry(i);

        Long64_t entryIdx = hasEntry ? (Long64_t)t->GetLeaf("mcmc_entry")->GetValue() : i;
        int isValidVal = hasValid ? (int)t->GetLeaf("isValid")->GetValue() : 1;
        int atLimitVal = hasAtLimit ? (int)t->GetLeaf("atLimit")->GetValue() : 0;
        if (atLimitVal != 0) isValidVal = 0;
        int statusVal = hasStatus ? (int)t->GetLeaf("Status")->GetValue() : 0;
        double chi2Val = hasChi2 ? t->GetLeaf("chi2")->GetValue() : 0.0;
        double massVal = hasMass ? t->GetLeaf(massBranch)->GetValue() : 0.0;
        double widthVal = hasWidth ? t->GetLeaf(widthBranch)->GetValue() : 0.0;
        double weightVal = hasWeight ? t->GetLeaf("weight")->GetValue() : 1.0;

        vecEntries.push_back(entryIdx);
        vecValid.push_back(isValidVal);
        vecStatus.push_back(statusVal);
        vecChi2.push_back(chi2Val);
        vecMass.push_back(massVal);
        vecWidth.push_back(widthVal);
        vecWeights.push_back(weightVal);

        for (size_t w = 0; w < waveNames.size(); ++w) {
            double kVal = t->GetLeaf(couplingBranches[w])->GetValue();
            mapCouplings[waveNames[w]].push_back(kVal);
        }
    }

    // Output is_valid
    out << "  \"is_valid\": [";
    for (size_t i = 0; i < vecValid.size(); ++i) {
        if (i > 0) out << ", ";
        out << vecValid[i];
    }
    out << "],\n";

    // Output status
    out << "  \"status\": [";
    for (size_t i = 0; i < vecStatus.size(); ++i) {
        if (i > 0) out << ", ";
        out << vecStatus[i];
    }
    out << "],\n";

    // Output weights
    out << "  \"weights\": [";
    for (size_t i = 0; i < vecWeights.size(); ++i) {
        if (i > 0) out << ", ";
        out << std::setprecision(6) << vecWeights[i];
    }
    out << "],\n";

    // Output chi2
    out << "  \"chi2\": [";
    for (size_t i = 0; i < vecChi2.size(); ++i) {
        if (i > 0) out << ", ";
        out << std::setprecision(6) << vecChi2[i];
    }
    out << "],\n";

    // Output mass
    out << "  \"mass\": [";
    for (size_t i = 0; i < vecMass.size(); ++i) {
        if (i > 0) out << ", ";
        out << std::setprecision(6) << vecMass[i];
    }
    out << "],\n";

    // Output width
    out << "  \"width\": [";
    for (size_t i = 0; i < vecWidth.size(); ++i) {
        if (i > 0) out << ", ";
        out << std::setprecision(6) << vecWidth[i];
    }
    out << "],\n";

    // Output couplings
    out << "  \"couplings\": {\n";
    for (size_t w = 0; w < waveNames.size(); ++w) {
        const std::string& wName = waveNames[w];
        out << "    \"" << wName << "\": [";
        const auto& vals = mapCouplings[wName];
        for (size_t i = 0; i < vals.size(); ++i) {
            if (i > 0) out << ", ";
            out << std::setprecision(8) << vals[i];
        }
        out << "]";
        if (w + 1 < waveNames.size()) out << ",\n";
        else out << "\n";
    }
    out << "  }\n";

    out << "}\n";
    out.close();
    f->Close();
    delete f;

    std::cout << "[OK] Exported MCMC resonance couplings (" << nEntries << " entries) to: " << outJsonPath << std::endl;
}

