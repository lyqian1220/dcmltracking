#ifndef MDCTRACKUTIL_H
#define MDCTRACKUTIL_H
#include "CLHEP/Geometry/Point3D.h"
#include "CLHEP/Matrix/SymMatrix.h"
#include "CLHEP/Matrix/Vector.h"
#include "CLHEP/Vector/LorentzVector.h"
#include "CLHEP/Vector/ThreeVector.h"
#include "GaudiKernel/SmartDataPtr.h"
#include "MagneticFieldSvc/IBesMagFieldSvc.h"
#include "McTruth/McParticle.h"
#include "McTruth/MdcMcHit.h"
#include "MdcCalibFunSvc/IMdcCalibFunSvc.h"
#include "MdcGeomSvc/IMdcGeomSvc.h"
#include "MdcRawEvent/MdcDigi.h"
#include "MdcRecEvent/RecMdcTrack.h"
#include <map>
#include <vector>

typedef std::vector<MdcDigi *> MdcDigiVec;
#ifndef ENABLE_BACKWARDS_COMPATIBILITY
typedef HepGeom::Point3D<double> HepPoint3D;
#endif
using namespace CLHEP;
using namespace Event;
// class MdcCalibFunSvc;

class MdcTrackUtil
{

public:
    MdcTrackUtil();
    ~MdcTrackUtil() {};
    static MdcTrackUtil *instance();

    int nLayerTrackPassed(const HepVector helix);
    int nLayerTrackPassed(const double helix[5]);
    HepVector patRecPar2BesPar(const HepVector &helixPar);
    HepSymMatrix patRecErr2BesErr(const HepSymMatrix &err);

    bool getParticleProperty(const Event::McParticle *particle, int &pid,
                             int &charge);
    bool getTruthPOCAPositionAndMomentum(const Event::McParticle *mcParticle,
                                         HepPoint3D &poca, Hep3Vector &momentum);
    bool pivotToMdcFirstLayer(const RecMdcTrack &recMdcTrack, HepPoint3D &pos,
                              Hep3Vector &mom);
    double getKLDivergence(const DstMdcTrack *recMdcTrack1,
                           const DstMdcTrack *recMdcTrack2);
    double getJSDivergence(const DstMdcTrack *recMdcTrack1,
                           const DstMdcTrack *recMdcTrack2);

    // return turnIds: map of identifier.value_type vs turn
    bool getTurnId(std::map<unsigned int, int> &turnIds, std::map<unsigned int, float> &scaledFltLen) const;

    // return maxDeltaMoms: map of trackIndex vs maxDeltaMomentum
    bool getMaxDeltaMom(std::map<unsigned int, double> &maxDeltaMoms,
                        std::map<unsigned int, double> &maxAngles,
                        std::map<unsigned int, double> &sumDeltaMoms,
                        std::map<unsigned int, double> &sumAngles) const;

    /// get delta momentum between first hit & last hit on tracks
    bool getDistFirstToLastHit(std::map<unsigned int, double> &distF2Ls,
                               std::map<unsigned int, double> &distL2Fs) const;

    int tagSimilarByExtrapolate(RecMdcTrack *trk1, RecMdcTrack *trk2,
                                double rCut = 5.0, double diffCut = 1.0,
                                bool debug = false);

    /// return map of key=McParticle trackId and value=number of digit on this
    /// particle
    void getNHitOnMcParticle(MdcDigiVec mdcDigiVec,
                             std::map<int, int> &nHitOnMcParticle) const;

    /// return map of McParticle of rec trackId
    void getNHitOnRecMdcTrack(
        std::vector<MdcDigi *> mdcDigiVec, RecMdcTrackCol *recMdcTrack,
        std::map<int, std::map<int, int>> &nHitOnRecMdcTrackWithMcParticleId,
        std::map<int, std::map<int, int>> &nAxialHitOnRecMdcTrackWithMcParticleId,
        int debug);

    bool compareDigiId(MdcDigi *digi1, MdcDigi *digi2);

    void sortMdcDigiVec(std::vector<MdcDigi*>& mdcDigiVec);

private:
    static MdcTrackUtil *_myself;
    IMdcGeomSvc *GetMdcGeomSvc();
    IMdcCalibFunSvc *GetMdcCalibFunSvc();
    IBesMagFieldSvc *GetMagneticFieldSvc();

    IMdcGeomSvc *mdcGeomSvc{nullptr};
    IMdcCalibFunSvc *mdcCalibFunSvc{nullptr};
    IBesMagFieldSvc *pIMF{nullptr};
    double Bz;
};
#endif
