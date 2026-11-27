#ifndef koBICPhotonInfo_h
#define koBICPhotonInfo_h 1

#include "G4VUserTrackInformation.hh"
#include "globals.hh"

class koBICPhotonInfo : public G4VUserTrackInformation {
public:
  koBICPhotonInfo() : fHasLGEnter(false), fLGCopyNo(-1), fLGEnterX(0.f), fLGEnterZ(0.f) {}
  virtual ~koBICPhotonInfo() {}

  void SetLGEnter(G4int copyNo, G4float x, G4float z) {
    fHasLGEnter = true;
    fLGCopyNo = copyNo;
    fLGEnterX = x;
    fLGEnterZ = z;
  }

  G4bool  HasLGEnter() const { return fHasLGEnter; }
  G4int   GetLGCopyNo() const { return fLGCopyNo; }
  G4float GetLGEnterX() const { return fLGEnterX; }
  G4float GetLGEnterZ() const { return fLGEnterZ; }

private:
  G4bool  fHasLGEnter;
  G4int   fLGCopyNo;
  G4float fLGEnterX;
  G4float fLGEnterZ;
};

#endif
