// 실행 예시:
// root -l -b -q 'drawPhoton2D.C("/u/user/changhui/koBIC2026/TBCERN2026b/build/analysis/2SF+BK_e-_500_MeV_tree.root", -1)'
// targetCopyNo >= 0 이면 해당 lgCopyNo만 그림 (예: 304 또는 214)

#include <cmath>
#include <vector>

void drawPhoton2D(const char* filename, int targetCopyNo = -1) {
  TFile* f = TFile::Open(filename, "READ");
  if (!f || f->IsZombie()) {
    Error("drawPhoton2D", "Cannot open file: %s", filename);
    return;
  }

  TTree* tree = (TTree*)f->Get("Ttree");
  if (!tree) {
    Error("drawPhoton2D", "Cannot find Ttree");
    return;
  }

  std::vector<int>*   ph_lgCopyNo   = nullptr;
  std::vector<float>* ph_lgEnterX   = nullptr;
  std::vector<float>* ph_lgEnterY   = nullptr;
  std::vector<float>* ph_sipmEnterX = nullptr;
  std::vector<float>* ph_sipmEnterY = nullptr;

  tree->SetBranchAddress("ph_lgCopyNo",   &ph_lgCopyNo);
  tree->SetBranchAddress("ph_lgEnterX",   &ph_lgEnterX);
  tree->SetBranchAddress("ph_lgEnterY",   &ph_lgEnterY);
  tree->SetBranchAddress("ph_sipmEnterX", &ph_sipmEnterX);
  tree->SetBranchAddress("ph_sipmEnterY", &ph_sipmEnterY);

  // LG 입구 및 SiPM 입구 2D 히스토그램 (필요에 따라 범위/빈 조절)
  TH2F* hLG_Bulk   = new TH2F("hLG_Bulk",   "Bulk LG Enter;X [mm];Y [mm]",     120, -20., 20., 120, -20., 20.);
  TH2F* hSiPM_Bulk = new TH2F("hSiPM_Bulk", "Bulk SiPM Enter;X [mm];Y [mm]",   130, -7.,  7.,   130, -7.,  7.);
  TH2F* hLG_SFIL   = new TH2F("hLG_SFIL",   "SFIL LG Enter;X [mm];Y [mm]",     120, -20., 20., 120, -20., 20.);
  TH2F* hSiPM_SFIL = new TH2F("hSiPM_SFIL", "SFIL SiPM Enter;X [mm];Y [mm]",   130, -7.,  7.,   130, -7.,  7.);

  hLG_Bulk->SetDirectory(nullptr);
  hSiPM_Bulk->SetDirectory(nullptr);
  hLG_SFIL->SetDirectory(nullptr);
  hSiPM_SFIL->SetDirectory(nullptr);

  Long64_t nEntries = tree->GetEntries();
  for (Long64_t i = 0; i < nEntries; ++i) {
    tree->GetEntry(i);
    if (!ph_lgCopyNo || !ph_lgEnterX || !ph_lgEnterY || !ph_sipmEnterX || !ph_sipmEnterY) continue;

    size_t n = ph_lgCopyNo->size();
    for (size_t k = 0; k < n; ++k) {
      int copyNo = (*ph_lgCopyNo)[k];
      if (targetCopyNo >= 0 && copyNo != targetCopyNo) continue;

      float lgX   = (*ph_lgEnterX)[k];
      float lgY   = (*ph_lgEnterY)[k];
      float sipmX = (*ph_sipmEnterX)[k];
      float sipmY = (*ph_sipmEnterY)[k];

      bool validLG = (lgX > -900.f);

      // 1. copyNo가 홀수일 경우 Y 부호 반전
      if (copyNo % 2 != 0) {
        if (validLG) lgY = -lgY;
     //   sipmY = -sipmY;
      }

      // 2. 1의 자리 수가 2, 3, 6, 7일 경우 X, Y 모두 부호 반전
      int unitDigit = std::abs(copyNo) % 10;
      if ((copyNo > 299 && unitDigit == 2) || unitDigit == 3 || unitDigit == 6 || unitDigit == 7) {
        if (validLG) {
          lgX = -lgX;
          lgY = -lgY;
        }
     //   sipmX = -sipmX;
      //  sipmY = -sipmY;
      }
/*
      if (copyNo < 300 && copyNo % 2 != 0) {
        lgY = -lgY;
        lgX = -lgX;
	}
*/	
      if (copyNo >= 200 && copyNo < 300) {
        if (validLG) hLG_Bulk->Fill(lgX, lgY);
        hSiPM_Bulk->Fill(sipmX, sipmY);
      } else if (copyNo >= 300 && copyNo < 400) {
        if (validLG) hLG_SFIL->Fill(lgX, lgY);
        hSiPM_SFIL->Fill(sipmX, sipmY);
      }
    }
  }

  gStyle->SetOptStat(0);
  TCanvas* c = new TCanvas("c_photon2D", "2D Photon Coordinates", 1200, 900);
  c->Divide(2, 2);

  c->cd(1); hLG_Bulk->Draw("COLZ");
  c->cd(2); hSiPM_Bulk->Draw("COLZ");
  c->cd(3); hLG_SFIL->Draw("COLZ");
  c->cd(4); hSiPM_SFIL->Draw("COLZ");

  // c->SaveAs("photon_2D_summary.png");
}
