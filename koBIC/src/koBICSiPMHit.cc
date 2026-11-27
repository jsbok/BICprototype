#include "koBICSiPMHit.hh"

G4ThreadLocal G4Allocator<koBICSiPMHit>* koBICSiPMHitAllocator = 0;

koBICSiPMHit::koBICSiPMHit(G4int wavBin, G4int timeBin)
: G4VHit(),
  fSiPMnum(0),
  fLGCopyNo(-1),
  fPhotons(0),
  fMuduleNum(999),
  fTowerXY(std::make_pair(-1,-1)),
  fInnerR(0.),
  fTowerH(0.),
  fWavBin(wavBin),
  fTimeBin(timeBin)
{}

koBICSiPMHit::~koBICSiPMHit() {}

koBICSiPMHit::koBICSiPMHit(const koBICSiPMHit &right)
: G4VHit() {
  fSiPMnum = right.fSiPMnum;
  fLGCopyNo = right.fLGCopyNo;
  fPhotons = right.fPhotons;
  fMuduleNum = right.fMuduleNum;
  fisLeft = right.fisLeft;
  fTowerXY = right.fTowerXY;
  fInnerR = right.fInnerR;
  fTowerH = right.fTowerH;
  fWavlenSpectrum = right.fWavlenSpectrum;
  fTimeStruct = right.fTimeStruct;
  fLGEnterX = right.fLGEnterX;
  fLGEnterZ = right.fLGEnterZ;
  fSiPMEnterX = right.fSiPMEnterX;
  fSiPMEnterZ = right.fSiPMEnterZ;
}

const koBICSiPMHit& koBICSiPMHit::operator=(const koBICSiPMHit &right) {
  fSiPMnum = right.fSiPMnum;
  fLGCopyNo = right.fLGCopyNo;
  fPhotons = right.fPhotons;
  fMuduleNum = right.fMuduleNum;
  fisLeft = right.fisLeft;
  fTowerXY = right.fTowerXY;
  fInnerR = right.fInnerR;
  fTowerH = right.fTowerH;
  fWavlenSpectrum = right.fWavlenSpectrum;
  fTimeStruct = right.fTimeStruct;
  fLGEnterX = right.fLGEnterX;
  fLGEnterZ = right.fLGEnterZ;
  fSiPMEnterX = right.fSiPMEnterX;
  fSiPMEnterZ = right.fSiPMEnterZ;
  return *this;
}
G4bool koBICSiPMHit::operator==(const koBICSiPMHit &right) const {
  return (fSiPMnum==right.fSiPMnum && fMuduleNum==right.fMuduleNum && fSiPMXZ==right.fSiPMXZ);
}

void koBICSiPMHit::Draw() {}

void koBICSiPMHit::Print() {}

void koBICSiPMHit::CountWavlenSpectrum(koBICInterface::hitRange range) {
  auto it = fWavlenSpectrum.find(range);
  if (it==fWavlenSpectrum.end()) fWavlenSpectrum.insert(std::make_pair(range,1));
  else it->second++;
}

void koBICSiPMHit::CountTimeStruct(koBICInterface::hitRange range) {
  auto it = fTimeStruct.find(range);
  if (it==fTimeStruct.end()) fTimeStruct.insert(std::make_pair(range,1));
  else it->second++;
}
