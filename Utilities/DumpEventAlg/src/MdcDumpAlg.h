//-------------------------------------------------------------
//Dump all the properties in MCParticle, MdcMcHit and MdcDigi
//-------------------------------------------------------------
#include "GaudiKernel/Algorithm.h"
#include "GaudiKernel/NTuple.h"
#include "MdcGeomSvc/IMdcGeomSvc.h"
#include "MdcCalibFunSvc/IMdcCalibFunSvc.h"
#include "RawDataProviderSvc/IRawDataProviderSvc.h"
#include "TVector3.h"
#include "VertexFit/Helix.h"

#include <string>
#include <fstream>
#include <map>

class MdcDigi;
class MdcTrackUtil;
class RecMdcHit;
namespace Event{
  class MdcMcHit;
}

class MdcDumpAlg:public Algorithm{
  public:
    MdcDumpAlg(const std::string& name, ISvcLocator* pSvcLocator);
    StatusCode initialize();
    StatusCode execute();
    StatusCode finalize();
    //int getChargeFromPID(int pid);
    //void fillMatchedMCParticleByCharge(int recCharge);
    //bool isPassTrackQualityCut(RecMdcTrack* mdcTrack);

  private:
    IMdcGeomSvc* m_mdcGeomSvc;
    const IMdcCalibFunSvc* m_mdcCalibFunSvc;
    IRawDataProviderSvc* m_rawDataProviderSvc;
    MdcTrackUtil* m_mdcTrackUtil;

    void initEvent();
    bool openCsvFile();
    bool openRootFile();
    bool dumpCsvFile();
    void getEventInfo();

    //file name of output csv files
    std::string m_csvFileName;
    std::ofstream m_csvFile;

    //get digi flag
    uint32_t m_getDigiFlag;

    bool m_isRtraw,m_isDst,m_isRec,m_dumpCsv,m_mergeRunEventNo,m_sortHitByGeomId;
    int m_iEvent,m_debug,m_nRecHitEvt_t,m_iFile,m_maxBatchSize,
        m_firstEvent,m_skipEvent,m_singleTrackPdgMC,m_minMdcDigi,
        m_run_t,m_evt_t,m_t0Stat_t,m_isRandomTrg_t,m_nTrack_t,m_chargeParticle_t,m_iEventFill;

    double m_t0_t,m_t0Truth_t,m_setPercent;
    HepPoint3D m_IP;

    Event::MdcMcHit* m_mdcMcHitMap[7000];
    std::map<unsigned int,int> m_turnIdMap;//global wire id(gid) vs turnId map

   
    int mcPartId,rec_mcPartId;
    int mcPartHits,rec_mcPartHits;
    double helixposx,helixposy,helixposz,helixe,helixmomx,helixmomy,helixmomz;
    
};



