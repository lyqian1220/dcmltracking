//-------------------------------------------------------------
// Dump all the properties in MCParticle, MdcMcHit and MdcDigi
//-------------------------------------------------------------
#include "GaudiKernel/Algorithm.h"
#include "TVector3.h"
#  include "CLHEP/Geometry/Point3D.h"
#  ifndef ENABLE_BACKWARDS_COMPATIBILITY
typedef HepGeom::Point3D<double> HepPoint3D;
#  endif
#include <string>
#include <fstream>
#include <map>

class IMdcGeomSvc;
class IMdcCalibFunSvc;
class IRawDataProviderSvc;
class MdcDigi;
class MdcTrackUtil;
class RecMdcHit;
// class Event::MdcMcHit;
namespace Event
{
    class MdcMcHit;
}

class MdcDumpAlg : public Algorithm
{
public:
    MdcDumpAlg(const std::string &name, ISvcLocator *pSvcLocator);
    StatusCode initialize();
    StatusCode execute();
    StatusCode finalize();

private:
    IMdcGeomSvc *m_mdcGeomSvc;
    IMdcCalibFunSvc *m_mdcCalibFunSvc;
    IRawDataProviderSvc *m_rawDataProviderSvc;
    MdcTrackUtil *m_mdcTrackUtil;

    void initializeTruthMap();
    bool openCsvFile();
    bool dumpCsvFile();
    void getEventInfo();

    // file name and file of output csv files
    std::string m_csvFileName;
    std::ofstream m_csvFile;

    int m_iEvent, m_debug, m_nRecHitEvt, m_iFile, m_maxBatchSize,
        m_firstEvent, m_skipEvent, m_singleTrackPdgMC, m_minMdcDigi,
        m_run, m_evt, m_t0Stat, m_isRandomTrg, m_nTrack, m_chargeParticle, m_iEventFill;
    int m_getDigiFlag;

    double m_t0;
    HepPoint3D m_IP;

    Event::MdcMcHit *m_mdcMcHitMap[7000];    // map of trackId vs MdcMcHit pointer
    std::map<unsigned int, int> m_turnIdMap; // global wire id(gid) vs turnId map

    // int mcPartId,rec_mcPartId;
    // int mcPartHits,rec_mcPartHits;
    // double helixposx,helixposy,helixposz,helixe,helixmomx,helixmomy,helixmomz;
};
