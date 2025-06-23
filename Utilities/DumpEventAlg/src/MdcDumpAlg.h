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
class RecMdcKalTrack;
class RecMdcTrack;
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
    bool dumpRootFile();
    bool bookTuple();
    void getEventInfo();
    void fillMdcMcHit();
    void fillMdcDigi();
    void fillRecEvent();
    void fillRecMdcTrack(RecMdcTrack*);
    void fillMdcKalTrack(RecMdcKalTrack* mdcKalTrack);
    int getTurnId(int gid);

    //file name of output csv files
    std::string m_csvFileNameMcParticle,m_csvFileNameDigiMc,m_csvFileNameDigi,
      m_csvFileNameMdcMcHit;
    //of output csv files
    std::ofstream m_csvFileMcParticle,m_csvFileDigiMc,m_csvFileDigi,
      m_csvFileMdcMcHit;

    //get digi flag
    uint32_t m_getDigiFlag;

    bool m_isRtraw,m_isDst,m_isRec,m_dumpCsv,m_dumpRoot,m_mergeRunEventNo,m_sortHitByGeomId;
    int m_iEvent,m_debug,m_nRecHitEvt_t,m_iFile,m_maxBatchSize,
        m_firstEvent,m_skipEvent,m_singleTrackPdgMC,m_minMdcDigi,
        m_run_t,m_evt_t,m_t0Stat_t,m_isRandomTrg_t,m_nTrack_t,m_chargeParticle_t,m_iEventFill;

    double m_t0_t,m_t0Truth_t,m_setPercent;
    HepPoint3D m_IP;

    Event::MdcMcHit* m_mdcMcHitMap[7000];
    std::map<unsigned int,int> m_turnIdMap;//global wire id(gid) vs turnId map
    std::map<int,std::map<int,int> > m_nHotOfMcTk;
    std::map<int,std::map<int,int> > m_nAxialHotOfMcTk;
   
    int mcPartId,rec_mcPartId;
    int mcPartHits,rec_mcPartHits;
    double helixposx,helixposy,helixposz,helixe,helixmomx,helixmomy,helixmomz;
    
    //tuple
    NTuple::Tuple* m_tuple;
    NTuple::Tuple* m_tupleEvt;

    NTuple::Item<int> m_runEvt,m_evtEvt,m_iEvt,m_run,m_evt,m_t0Stat,
      m_isRandomTrg,m_nDigi,m_nTrack,m_nTracks,m_mdcTracks,m_kalTracks,
      m_pdgFirstHitMC,m_nMCHitEvt,m_nSignalDigiEvt,m_nRecHitEvt,m_nMcHit,
      m_isMdcKalTrackValid,m_isMdcTrackValid,m_trackId,m_charge,m_pdgMC,
      m_chargeMC,m_tkStat,m_ndof,m_nHits,m_nSter,m_nLayer,m_nMdcMcHits,
      m_nHitKal,m_totalCharged,m_trkIdMC,
      m_recNTrack,m_fakeNTrack,m_count_MdcValid,m_count_KalValid,
      m_nRecHits,m_nRecPartHits,m_mcPartHits;
    
    // NTuple::Item<int> m_nHits_pos211, m_nHits_neg211, m_nDigi_pos211, m_nDigi_neg211; 
    // NTuple::Array<int> m_recgid_pos211, m_recgid_neg211, m_digi_pos211, m_digi_neg211;

    
    NTuple::Item<double> m_t0,m_t0Evt,m_t0TruthEvt,m_t0Truth,m_cosThetaMCEvt,
      m_pMC,m_pFirstHitMC,m_ptMC,m_cosThetaMC,m_pxy,m_px,m_py,m_pz,m_p,m_theta,
      m_phi,m_x,m_y,m_z,m_r,m_chi2,m_vx0,m_vy0,m_vz0,m_fiTerm,m_d0IP,m_phi0IP,
      m_z0IP,m_pIP,
      m_pt,m_costheta,m_d0MC,m_d0Kal,m_cosKal;

    // NTuple::Item<double> m_recpxy_211, m_rectheta_211, m_recphi_211, m_recpxy_neg211, m_rectheta_neg211, m_recphi_neg211;
    // NTuple::Item<double> m_ratio_digi_neg, m_ratio_digi_pos;

    NTuple::Array<int> m_digiLayer,m_digiCell,m_digiTrackIndex,m_digiRawTime,
      m_digiRawCharge,m_nDigiPerLayer,m_nRecHitPerLayer,m_gidMC,m_layerMC,
      m_cellMC,m_gid,m_layer,m_cell,m_isGrouped,m_hitId,m_trkId,m_lr,m_hitStat,
      m_mdcID,m_turnIdMC,m_layerKal,m_cellKal,m_gidKal;
    NTuple::Array<double> m_nMCHitPerLayer,m_helixMCEvt,m_nDigiSignalPerLayer,
      m_digiOccupancy,m_rawHitEff,m_recHitEff,m_momFirstHitMC,m_driftDistMC,
      m_helix,m_helixIP,m_helixMC,m_momMC,m_err,m_ddl,m_ddr,m_errddl,m_errddr,
      m_chi2add,m_rawTime,m_rawCharge,m_driftTime,m_doca,m_docaMC,m_entra,
      m_zHit,m_fltLen,m_rawHitEffAll,m_recHitEffAll,m_d0IPKal,m_phi0IPKal,
      m_z0IPKal,m_pIPKal,m_pzHelixKal,m_pFHelixKal,m_driftDistKal,m_docaInclKal,
      m_docaExclKal,m_eAngleKal,m_vertexMC,m_p4MC,m_p4Kal,m_vertexKal;
    NTuple::Matrix<double> m_posHitMC,m_momHitMC,m_eastEndPoint,m_westEndPoint,
      m_pocaOnWireMC,m_helixIPKal,m_zHelixKal,m_fHelixKal,m_errmatIPKal;
};



