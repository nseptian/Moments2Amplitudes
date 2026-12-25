// Helper macro to export resonance parameters and couplings to JSON for cross-section evaluation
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
    TString ExtractTrailingDigits(const TString& name) {
        Ssiz_t end = name.Length();
        while (end > 0 && isdigit(name[end - 1])) --end;
        return (end < name.Length()) ? TString(name(end, name.Length() - end)) : TString("");
    }

    // Dynamically locate MD_shared_<model>_<field>[1|2] branch for any resonance name.
    // Sets outModel to the matched <model> suffix (e.g. "f2_1270_1525") and outSlot to 0/1/2.
    TString FindSharedBranch(TTree* t, const TString& res, const char* field,
                             TString& outModel, int& outSlot) {
        outModel = res;
        outSlot = 0;

        // 1. Exact single-resonance match: MD_shared_<res>_<field>
        TString exact = Form("MD_shared_%s_%s", res.Data(), field);
        if (t->GetLeaf(exact)) return exact;

        // 2. Direct numbered match: MD_shared_<res>_<field>1 / 2
        for (int idx = 1; idx <= 2; ++idx) {
            TString numbered = Form("MD_shared_%s_%s%d", res.Data(), field, idx);
            if (t->GetLeaf(numbered)) {
                outSlot = idx;
                return numbered;
            }
        }

        // 3. Scan composite MD_shared_<model>_<field>[1|2] branches matching res or its trailing mass token
        TString resDigits = ExtractTrailingDigits(res);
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
            stripped.Remove(0, 10); // strip "MD_shared_"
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

            // Match trailing numeric token against positional token in composite model (e.g. "a2_1320_1700")
            if (slot > 0 && !resDigits.IsNull() && stripped.Contains(resDigits)) {
                // Split stripped by '_' from right to check whether slot matches token order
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

void ExportResonanceCouplings(
    const char* rootFilePath,
    const char* resonanceName,
    const char* outJsonPath
) {
    TFile* f = TFile::Open(rootFilePath, "READ");
    if (!f || f->IsZombie()) {
        std::cerr << "Error: cannot open ROOT file " << rootFilePath << std::endl;
        if (f) delete f;
        return;
    }

    TTree* t = (TTree*)f->Get("mass_dependent_params");
    if (!t) t = (TTree*)f->Get("central_params");
    if (!t) t = (TTree*)f->Get("all_params");
    if (!t) {
        std::cerr << "Error: tree 'mass_dependent_params' (or 'central_params'/'all_params') not found in " << rootFilePath << std::endl;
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

    t->GetEntry(0);
    TString res(resonanceName);

    // 1. Dynamically resolve Mass and Width branches
    double massVal = 0.0, massErr = 0.0;
    double widthVal = 0.0, widthErr = 0.0;

    TString matchedModel = res;
    int matchedSlot = 0;
    TString widthModel = res;
    int widthSlot = 0;

    TString massBranch = FindSharedBranch(t, res, "Mass", matchedModel, matchedSlot);
    TString widthBranch = FindSharedBranch(t, res, "Width", widthModel, widthSlot);

    if (!massBranch.IsNull() && t->GetLeaf(massBranch)) {
        massVal = t->GetLeaf(massBranch)->GetValue();
        TString massErrBranch = massBranch + "_error";
        if (t->GetLeaf(massErrBranch)) massErr = t->GetLeaf(massErrBranch)->GetValue();
    }
    if (!widthBranch.IsNull() && t->GetLeaf(widthBranch)) {
        widthVal = t->GetLeaf(widthBranch)->GetValue();
        TString widthErrBranch = widthBranch + "_error";
        if (t->GetLeaf(widthErrBranch)) widthErr = t->GetLeaf(widthErrBranch)->GetValue();
    }

    out << "{\n";
    out << "  \"resonance\": \"" << res.Data() << "\",\n";
    out << "  \"mass\": " << std::setprecision(8) << massVal << ",\n";
    out << "  \"mass_error\": " << std::setprecision(8) << massErr << ",\n";
    out << "  \"width\": " << std::setprecision(8) << widthVal << ",\n";
    out << "  \"width_error\": " << std::setprecision(8) << widthErr << ",\n";
    out << "  \"couplings\": {\n";

    // 2. Iterate branches to find MD_{wave}_{model}_k or _k1/_k2
    TObjArray* branches = t->GetListOfBranches();
    bool first = true;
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
            double kVal = t->GetLeaf(bName)->GetValue();
            double kErr = 0.0;
            TString errBranch = Form("%s_error", bName.Data());
            if (t->GetLeaf(errBranch)) {
                kErr = t->GetLeaf(errBranch)->GetValue();
            }

            int refl = 0;
            if (waveName.BeginsWith("a_")) refl = 1;
            else if (waveName.BeginsWith("b_")) refl = -1;

            if (!first) out << ",\n";
            first = false;

            out << "    \"" << waveName.Data() << "\": {\n";
            out << "      \"k\": " << std::setprecision(8) << kVal << ",\n";
            out << "      \"k_error\": " << std::setprecision(8) << kErr << ",\n";
            out << "      \"reflectivity\": " << refl << "\n";
            out << "    }";
        }
    }

    out << "\n  }\n}\n";
    out.close();
    f->Close();
    delete f;

    std::cout << "[OK] Exported resonance couplings to: " << outJsonPath << std::endl;
}

