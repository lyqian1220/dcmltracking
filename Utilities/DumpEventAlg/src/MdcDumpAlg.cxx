#include "MdcDumpAlg.h"
#include "EventModel/EventHeader.h"
#include "EvTimeEvent/RecEsTime.h"
#include "EvtRecEvent/EvtRecEvent.h"
#include "EvtRecEvent/EvtRecTrack.h"
#include "GaudiKernel/Algorithm.h"
#include "GaudiKernel/Bootstrap.h"
#include "GaudiKernel/IDataProviderSvc.h"
#include "GaudiKernel/IPartPropSvc.h"
#include "GaudiKernel/ISvcLocator.h"
#include "GaudiKernel/MsgStream.h"
#include "GaudiKernel/PropertyMgr.h"
#include "GaudiKernel/SmartDataPtr.h"
#include "HepPDT/ParticleData.hh"
#include "HepPDT/ParticleDataTable.hh"
#include "HltEvent/DstHltInf.h"
#include "HltEvent/HltInf.h"
#include "Identifier/MdcID.h"
#include "McTruth/McParticle.h"
#include "McTruth/MdcMcHit.h"
#include "MdcCalibFunSvc/IMdcCalibFunSvc.h"
#include "MdcGeomSvc/IMdcGeomSvc.h"
#include "MdcRawEvent/MdcDigi.h"
#include "MdcRecEvent/RecMdcHit.h"
#include "MdcRecEvent/RecMdcTrack.h"
#include "MdcRecEvent/RecMdcKalTrack.h"
#include "MdcGeom/MdcSWire.h"
#include "RawDataProviderSvc/IRawDataProviderSvc.h"
#include "RawDataProviderSvc/MdcRawDataProvider.h"
#include "RawEvent/RawDataUtil.h"
#include "MdcTrackHelper/MdcTrackUtil.h"
#include "VertexFit/Helix.h"
#include "VertexDbSvc/IVertexDbSvc.h"

#include <iostream>
#include <sstream>
#include <vector>

using namespace std;
using namespace Event;

const double xmass[5] = {0.000511, 0.105658, 0.139570,0.493677, 0.938272};

// DECLARE_COMPONENT(MdcDumpAlg)

MdcDumpAlg::MdcDumpAlg(const std::string& name,ISvcLocator* pSvcLocator):
    Algorithm(name,pSvcLocator)
{
  ///Declare the properties
  declareProperty("debug",                m_debug=true);
  declareProperty("dumpCsv",              m_dumpCsv=false);
  declareProperty("csvFileNameMcParticle",m_csvFileNameMcParticle="mcParticle.csv");
  declareProperty("csvFileNameMcHit",     m_csvFileNameMdcMcHit="mdcMcHit.csv");
  declareProperty("csvFileNameDigi",      m_csvFileNameDigi="mdcDigi.csv");
  declareProperty("csvFileNameDigiMc",    m_csvFileNameDigiMc ="mdcDigiMc.csv");
  declareProperty("maxBatchSize",         m_maxBatchSize=50000);
  declareProperty("dumpRoot",             m_dumpRoot=true);
  declareProperty("isRtraw",              m_isRtraw=false);
  declareProperty("isDst",                m_isDst=false);
  declareProperty("isRec",                m_isRec=true);
  declareProperty("getDigiFlag",          m_getDigiFlag = 0);
  declareProperty("firstEvent",           m_firstEvent=-999);
  declareProperty("skipEvent",            m_skipEvent=-999);
  declareProperty("mergeRunEventNo",      m_mergeRunEventNo=true);
  declareProperty("sortHitByGeomId",      m_sortHitByGeomId=true);
  declareProperty("setPercent",           m_setPercent=0.6);


}

bool compareDigiId(MdcDigi* digi1, MdcDigi* digi2){
  return digi1->identify().get_value() < digi2->identify().get_value();
}

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * *
StatusCode MdcDumpAlg::initialize(){
  MsgStream log(msgSvc(),name());
  log<<MSG::INFO<<"in initialize()"<<endmsg;

  m_iEvent=0;
  m_iEventFill=0;
  m_iFile=0;

  m_tupleEvt=nullptr;
  m_tuple=nullptr;

  ///Get MdcTrackUtil
  m_mdcTrackUtil=MdcTrackUtil::instance();

  ///Get RawDataProviderSvc
  StatusCode sc=service("RawDataProviderSvc",m_rawDataProviderSvc);
  if (sc.isFailure()){
    log<<MSG::FATAL<<"Could not load RawDataProviderSvc!"<<endmsg;
    return StatusCode::FAILURE;
  }

  ///Get MdcCalibFunSvc
  sc = service ("MdcCalibFunSvc",m_mdcCalibFunSvc);
  if(sc.isFailure()){
    log << MSG::FATAL << "Could not load MdcCalibFunSvc!" << endmsg;
    return StatusCode::FAILURE;
  }

  ///Get MdcGeomSvc
  sc=service("MdcGeomSvc",m_mdcGeomSvc);
  if(sc.isFailure()){
    log<<MSG::FATAL<<"Could not load MdcGeomSvc!"<<endmsg;
    return StatusCode::FAILURE;
  }

  if(m_dumpRoot&&(!bookTuple())){
    return StatusCode::FAILURE;
  }

  return StatusCode::SUCCESS;
}

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * *
StatusCode MdcDumpAlg::execute(){
  MsgStream log(msgSvc(), name());
  log<<MSG::INFO<<"in execute()"<<endmsg;

  ///Get EventHeader
  SmartDataPtr<Event::EventHeader> eventHeader(eventSvc(),"/Event/EventHeader");
  if(!eventHeader){
    std::cout<<"Could not find Event Header"<<std::endl;
    return StatusCode::SUCCESS;
  }

  m_run_t=eventHeader->runNumber();
  m_evt_t=eventHeader->eventNumber();
  if(m_debug) std::cout<<m_run_t<<" "<<m_evt_t<<std::endl;

  initEvent();

  getEventInfo();

  if(m_dumpCsv&&(!dumpCsvFile()))return StatusCode::FAILURE;
  if(m_dumpRoot&&(!dumpRootFile()))return StatusCode::FAILURE;

  m_iEvent++;
  
  return StatusCode::SUCCESS;
}

void MdcDumpAlg::initEvent(){
  for(int i=0;i<7000;i++){m_mdcMcHitMap[i]=nullptr;}
  m_turnIdMap.clear();
  std::map<unsigned int,int>().swap(m_turnIdMap);
  m_mdcTrackUtil->getTurnId(m_turnIdMap);
  /*
  if(m_debug){
    std::cout<<" m_turnIdMap "<<std::endl;
    for(std::map<unsigned int,int>::iterator it = m_turnIdMap.begin(); it!=m_turnIdMap.end(); it++){
      cout<<it->first<<" "<<it->second<<endl;
    }
  }
  */

}//end of initEvent

///open csv file
bool MdcDumpAlg::openCsvFile(){
  MsgStream log(msgSvc(),name());
  ///close csv files
  if(m_csvFileMcParticle.is_open()) m_csvFileMcParticle.close();
  if(m_csvFileDigiMc.is_open())m_csvFileDigiMc.close();
  if(m_csvFileDigi.is_open())m_csvFileDigi.close();
  if(m_csvFileMdcMcHit.is_open())m_csvFileMdcMcHit.close();

  stringstream fName;
  string temp=m_csvFileNameMcParticle.substr(0,m_csvFileNameMcParticle.rfind("."));
  fName.str("");
  fName<<temp<<"_"<<m_iFile<<".csv";
  m_csvFileMcParticle.open(fName.str().c_str(),ios::out);
  if(!m_csvFileMcParticle.is_open()) {
    std::cout<<"failed to open "<<m_csvFileNameMcParticle<<std::endl;
    return false;
  }else{
    std::cout<<"open new file:"<<fName.str()<<std::endl;
  }

  temp=m_csvFileNameMdcMcHit.substr(0,m_csvFileNameMdcMcHit.rfind("."));
  fName.str("");
  fName<<temp<<"_"<<m_iFile<<".csv";
  m_csvFileMdcMcHit.open(fName.str().c_str(),ios::out);
  // if(!m_csvFileMdcMcHit.is_open()) {
  //   std::cout<<"failed to open "<<m_csvFileMdcMcHit<<std::endl;
  //   return false;
  // }else{
  //   std::cout<<"open new file:"<<fName.str()<<std::endl;
  // }

  ///open new csv files
  temp=m_csvFileNameDigi.substr(0, m_csvFileNameDigi.rfind("."));
  fName.str("");
  fName<<temp<<"_"<<m_iFile<<".csv";
  m_csvFileDigi.open(fName.str().c_str(), ios::out);
  if (!m_csvFileDigi.is_open()) {
    std::cout<<"failed to open "<<m_csvFileNameDigi<<std::endl;
    return false;
  }else{
    std::cout<<"open new file:"<<fName.str()<<std::endl;
  }

  temp=m_csvFileNameDigiMc.substr(0,m_csvFileNameDigiMc.rfind("."));
  fName.str("");
  fName<<temp<<"_"<<m_iFile<<".csv";
  m_csvFileDigiMc.open(fName.str().c_str(), ios::out);
  if (!m_csvFileDigiMc.is_open()) {
    std::cout<<"failed to open "<<m_csvFileNameDigiMc<<std::endl;
    return false;
  }else{
    std::cout<<"open new file:"<<fName.str()<<std::endl;
  }

  if(!m_mergeRunEventNo){
    m_csvFileMcParticle<<"run,event,";
    m_csvFileMdcMcHit<<"run,event,";
    m_csvFileDigi<<"run,event,";
    m_csvFileDigiMc<<"run,event,";
  }else{
    m_csvFileMcParticle<<"event,";
    m_csvFileMdcMcHit<<"event,";
    m_csvFileDigi<<"event,";
    m_csvFileDigiMc<<"event,";
  }
  m_csvFileMcParticle<<"trackIndex,currentTrackPID,statusFlags,primaryParticle,leafParticle,decayFromGenerator,decayInFlight,motherTrackIndex,motherPID,numOfDaughter,vertexIndex0,vertexIndex1,initialFourMomentumx,initialFourMomentumy,initialFourMomentumz,initialFourMomentumt,initialPositionx,initialPositiony,initialPositionz,initialPositiont,finalPositionx,finalPositiony,finalPositionz,finalPositiont,"<<std::endl;
  m_csvFileMdcMcHit<<"layer,cell,gid,trackIndex,turnId,currentTrackPID,isSecondary,digiIdx,posx,posy,posz,momx,momy,momz,driftdistance,depositeEnergy,positionFlag,flightLength,creatorProcess,"<<std::endl;
  m_csvFileDigi<<"trackIndex,gid,layer,cell,rawTime,rawCharge,overflow,rawDriftTime,rawDriftDist,"<<std::endl;
  m_csvFileDigiMc<<"trackIndex,gid,layer,cell,rawTime,rawCharge,overflow,rawDriftTime,rawDriftDist,rawDriftDistErr,centerX,centerY,radius,chargeParticle,currentTrackPID,isScondary,posx,posy,posz,momx,momy,momz,driftdistance,depositeEnergy,positionFlag,flightLength,creatorProcess,turnID,t0,"<<std::endl;


  m_iFile++;
  return true;
}

bool MdcDumpAlg::bookTuple(){
  NTuplePtr nt1(ntupleSvc(),"MdcDumpAlg/event");
  if(nt1){
    m_tupleEvt=nt1;
  }else{
    m_tupleEvt=ntupleSvc()->book("MdcDumpAlg/event",CLID_ColumnWiseTuple,"Event");
    if(!m_tupleEvt){
      std::cout<<"book ntuple MdcDumpAlg/event failed!"<<std::endl;
      return false;
    }
  }
  NTuplePtr nt(ntupleSvc(),"MdcDumpAlg/tracks");
  if(nt){
    m_tuple=nt;
  }else{
    m_tuple=ntupleSvc()->book("MdcDumpAlg/tracks",CLID_ColumnWiseTuple,"Tracks");
    if(!m_tuple){
      std::cout<<"book ntuple MdcDumpAlg/tracks failed!"<<std::endl;
      return false;
    }
  }
  StatusCode sc;
  sc = m_tupleEvt->addItem("run",m_runEvt);
  sc = m_tupleEvt->addItem("evt",m_evtEvt);
  sc = m_tupleEvt->addItem("t0",m_t0Evt);
  sc = m_tupleEvt->addItem("t0Truth",m_t0TruthEvt);

  sc = m_tupleEvt->addItem("mdcTracks",m_mdcTracks);
  sc = m_tupleEvt->addItem("kalTracks",m_kalTracks);

  //MDC Digi
  sc = m_tupleEvt->addItem("nDigi",m_nDigi,0,7000);
  sc = m_tupleEvt->addItem("digiLayer",m_nDigi,m_digiLayer);
  sc = m_tupleEvt->addItem("digiCell",m_nDigi,m_digiCell);
  sc = m_tupleEvt->addItem("digiTrackkIndex",m_nDigi,m_digiTrackIndex);
  sc = m_tupleEvt->addItem("digiRawTime",m_nDigi,m_digiRawTime);
  sc = m_tupleEvt->addItem("digiRawCharge",m_nDigi,m_digiRawCharge);

  //truth hit
  sc = m_tupleEvt->addItem("nMCHit",m_nMcHit,0,8000);
  sc = m_tupleEvt->addItem("nMCHitPerLayer",43,m_nMCHitPerLayer);
  sc = m_tupleEvt->addIndexedItem("layerMC",m_nMcHit,m_layerMC);
  sc = m_tupleEvt->addIndexedItem("cellMC",m_nMcHit,m_cellMC);
  sc = m_tupleEvt->addIndexedItem("gidMC",m_nMcHit,m_gidMC);
  sc = m_tupleEvt->addIndexedItem("driftDistMC",m_nMcHit,m_driftDistMC);
  sc = m_tupleEvt->addIndexedItem("posHitMC",m_nMcHit,3,m_posHitMC);
  sc = m_tupleEvt->addIndexedItem("momHitMC",m_nMcHit,3,m_momHitMC);
  sc = m_tupleEvt->addIndexedItem("eastEndpoint",m_nMcHit,3,m_eastEndPoint);
  sc = m_tupleEvt->addIndexedItem("westEndpoint",m_nMcHit,3,m_westEndPoint);
  sc = m_tupleEvt->addIndexedItem("pocaOnWire",m_nMcHit,2,m_pocaOnWireMC);
  sc = m_tupleEvt->addItem("nMCHitEvt",m_nMCHitEvt);

  ///-----------------------------------------------
  ///track tuple
  sc = m_tuple->addItem("run",m_run);
  sc = m_tuple->addItem("evt",m_evt);
  sc = m_tuple->addItem("iEvt",m_iEvt);
  

  //t0
  sc = m_tuple->addItem("t0",m_t0);
  sc = m_tuple->addItem("t0Stat",m_t0Stat);
  sc = m_tuple->addItem("t0Truth",m_t0Truth);
  sc = m_tuple->addItem("isRandomTrg",m_isRandomTrg);

  //event
  sc = m_tuple->addItem("nTrack",m_nTrack);//del

  sc = m_tuple->addItem("nTracks",m_nTracks);
  sc = m_tuple->addItem("nRecHits",m_nRecHits);
  sc = m_tuple->addItem("nRecPartHits",m_nRecPartHits);
  sc = m_tuple->addItem("mcPartHits",m_mcPartHits);

  sc = m_tuple->addItem("totalCharged",m_totalCharged);
  sc = m_tuple->addItem("isMdcTrkValid",m_isMdcTrackValid);
  sc = m_tuple->addItem("isMdcKalTrkValid",m_isMdcKalTrackValid);
  

  //mcParticle
  sc = m_tuple->addItem("pt",m_pt);
  sc = m_tuple->addItem("costheta", m_costheta);
  sc = m_tuple->addItem("vertexMC", 3, m_vertexMC);
  sc = m_tuple->addItem("p4MC", 4, m_p4MC);
  sc = m_tuple->addItem("d0MC", m_d0MC);
  sc = m_tuple->addItem("d0Kal", m_d0Kal);
  sc = m_tuple->addItem("cosKal", m_cosKal);

  //RecMdcTrack
  sc = m_tuple->addItem("count_MdcValid",m_count_MdcValid);
  sc = m_tuple->addItem("count_KalValid",m_count_KalValid);

  sc = m_tuple->addItem("trackId",m_trackId);
  sc = m_tuple->addItem("helix",5,m_helix);
  sc = m_tuple->addItem("helixIP",5,m_helixIP);
  sc = m_tuple->addItem("charge",m_charge);
  sc = m_tuple->addItem("d0IP",m_d0IP);
  sc = m_tuple->addItem("phi0IP",m_phi0IP);
  sc = m_tuple->addItem("z0IP",m_z0IP);
  sc = m_tuple->addItem("pIP",m_pIP);
  sc = m_tuple->addItem("pxy",m_pxy);
  sc = m_tuple->addItem("px",m_px);
  sc = m_tuple->addItem("py",m_py);
  sc = m_tuple->addItem("pz",m_pz);
  sc = m_tuple->addItem("p",m_p);
  sc = m_tuple->addItem("theta",m_theta);
  sc = m_tuple->addItem("phi",m_phi);
  sc = m_tuple->addItem("x",m_x);
  sc = m_tuple->addItem("y",m_y);
  sc = m_tuple->addItem("z",m_z);
  sc = m_tuple->addItem("r",m_r);
  sc = m_tuple->addItem("tkStat",m_tkStat);
  sc = m_tuple->addItem("chi2",m_chi2);
  sc = m_tuple->addItem("ndof",m_ndof);
  sc = m_tuple->addItem("err",15,m_err);
  sc = m_tuple->addItem("nSter",m_nSter);
  sc = m_tuple->addItem("nLayer",m_nLayer);
  sc = m_tuple->addItem("vx0",m_vx0);
  sc = m_tuple->addItem("vy0",m_vy0);
  sc = m_tuple->addItem("vz0",m_vz0);
  sc = m_tuple->addItem("fiTerm",m_fiTerm);

  sc = m_tuple->addItem("nHits",m_nHits,0,7000);
  sc = m_tuple->addItem("hitId",m_nHits,m_hitId);
  sc = m_tuple->addItem("trkId",m_nHits,m_trkId);
  sc = m_tuple->addItem("layer",m_nHits,m_layer);
  sc = m_tuple->addItem("cell",m_nHits,m_cell);
  sc = m_tuple->addItem("gid",m_nHits,m_gid);
  sc = m_tuple->addItem("isGrouped",m_nHits,m_isGrouped);
  sc = m_tuple->addItem("ddl",m_nHits,m_ddl);
  sc = m_tuple->addItem("ddr",m_nHits,m_ddr);
  sc = m_tuple->addItem("erddl",m_nHits,m_errddl);
  sc = m_tuple->addItem("erddr",m_nHits,m_errddr);
  sc = m_tuple->addItem("chi2add",m_nHits,m_chi2add);
  sc = m_tuple->addItem("lr",m_nHits,m_lr);
  sc = m_tuple->addItem("hitStat",m_nHits,m_hitStat);
  sc = m_tuple->addItem("mdcID",m_nHits,m_mdcID);
  sc = m_tuple->addItem("rawTime",m_nHits,m_rawTime);
  sc = m_tuple->addItem("rawCharge",m_nHits,m_rawCharge);
  sc = m_tuple->addItem("driftTime",m_nHits,m_driftTime);
  sc = m_tuple->addItem("doca",m_nHits,m_doca);
  sc = m_tuple->addItem("docaMC",m_nHits,m_docaMC);
  sc = m_tuple->addItem("entra",m_nHits,m_entra);
  sc = m_tuple->addItem("zHit",m_nHits,m_zHit);
  sc = m_tuple->addItem("fltLen",m_nHits,m_fltLen);
  sc = m_tuple->addItem("turnIdMC",m_nHits,m_turnIdMC);

  // --- Matched MC track Yipu Liao
  //sc = m_tuple->addItem("MCtrkid",10,m_trkIdMC);
  //sc = m_tuple->addItem("Nsharehit",10,m_Nsharehit);
  //sc = m_tuple->addItem("Nmcmatch",m_Nmcmatch);
  ////truth track
  //sc = m_tuple->addItem("helixMC",5,m_helixMC);
  //sc = m_tuple->addItem("pMC",m_pMC);
  sc = m_tuple->addItem("pFirstHitMC",m_pFirstHitMC);
  sc = m_tuple->addItem("momFirstHitMC",3,m_momFirstHitMC);
  sc = m_tuple->addItem("pdgFirstHitMC",m_pdgFirstHitMC);

  //sc = m_tuple->addItem("ptMC",m_ptMC);
  //sc = m_tuple->addItem("momMC",3,m_momMC);
  //sc = m_tuple->addItem("cosThetaMC",m_cosThetaMC);
  //sc = m_tuple->addItem("chargeMC",m_chargeMC);
  //sc = m_tuple->addItem("pdgMC",m_pdgMC);

  ////MdcKalTrack
  sc = m_tuple->addItem("p4Kal",4,m_p4Kal);
  sc = m_tuple->addItem("vertexKal",3,m_vertexKal);

  sc = m_tuple->addItem("helixIPKal",5,5,m_helixIPKal);
  sc = m_tuple->addItem("zHelixKal",5,5,m_zHelixKal);
  sc = m_tuple->addItem("fHelixKal",5,5,m_fHelixKal);
  sc = m_tuple->addItem("d0IPKal",5,m_d0IPKal);
  sc = m_tuple->addItem("phi0IPKal",5,m_phi0IPKal);
  sc = m_tuple->addItem("z0IPKal",5,m_z0IPKal);
  sc = m_tuple->addItem("pIPKal",5,m_pIPKal);
  sc = m_tuple->addItem("errmatIPKal",5,15,m_errmatIPKal);
  sc = m_tuple->addItem("pFHelixKal",5,m_pFHelixKal);

  sc = m_tuple->addItem("nHitKal",m_nHitKal,0,7000);
  sc = m_tuple->addItem("layerKal",m_nHitKal,m_layerKal);
  sc = m_tuple->addItem("cellKal",m_nHitKal,m_cellKal);
  sc = m_tuple->addItem("cellKal",m_nHitKal,m_gidKal);
  sc = m_tuple->addItem("driftDistKal",m_nHitKal,m_driftDistKal);
  sc = m_tuple->addItem("docaIncl",m_nHitKal,m_docaInclKal);
  sc = m_tuple->addItem("docaExcl",m_nHitKal,m_docaExclKal);
  sc = m_tuple->addItem("eAngle",m_nHitKal,m_eAngleKal);

  return true;
}

bool MdcDumpAlg::dumpRootFile(){
  MsgStream log(msgSvc(),name());
  // int mdcInvalid = 0;
  // int kalInvalid = 0;

  fillMdcMcHit();
  
  fillMdcDigi();

  fillRecEvent();

  // std::cout << "mdc Invalid counts: "<< mdcInvalid << std::endl;
  // std::cout << "kal Invalid counts: "<< kalInvalid << std::endl;
  
  if(m_tuple) m_iEvt=m_iEventFill;

  if(m_tupleEvt){
    
    m_runEvt=m_run_t;
    m_evtEvt=m_evt_t;

    //check mdcTrackCol
    SmartDataPtr<RecMdcTrackCol> mdcTrackCol(eventSvc(),"/Event/Recon/RecMdcTrackCol");
    m_mdcTracks = mdcTrackCol->size();

    SmartDataPtr<RecMdcKalTrackCol> mdcKalTrackCol(eventSvc(),"/Event/Recon/RecMdcKalTrackCol");
    m_kalTracks = mdcKalTrackCol->size();

    // if( !mdcTrackCol ) {
    //   std::cout << "Could NOT find RecMdcTrackCol!  Run = " << m_runEvt << "  Event = " << m_evtEvt << std::endl;
    //   return StatusCode::SUCCESS;
    // }
    // std::cout<< "MdcTrackCol_size "<< mdcTrackCol->size() << std::endl;
    
    //check mdcKalTrackCol
    
    // if( !mdcKalTrackCol ) {
    //   std:cout << "No MdcKalTrackCol!   Run = " << m_runEvt << "  Event = " << m_evtEvt << std::endl;
    //   return StatusCode::SUCCESS;
    // }
    // std::cout<< "MdcKalTrackCol_size "<< mdcKalTrackCol->size() << std::endl;
    
  std::cout<<"**********This is Event  "<<m_evtEvt<<" finished!**********"<<std::endl;
  StatusCode sc;
  sc = m_tupleEvt->write();
  }

  m_iEventFill++;
  return true;
}

bool MdcDumpAlg::dumpCsvFile(){
  ///open file

  if(m_debug) std::cout<<"m_iEvent "<<m_iEvent<<" m_maxBatchSize "<<m_maxBatchSize<<std::endl;
  if(0==m_iEvent%m_maxBatchSize){
    if(!openCsvFile()){
      if(m_debug) std::cout<<"open csv falied"<<std::endl;
      return false;
    }
  }

  int run=m_run_t;
  int evt=m_evt_t;
  // MdcSWire wire;
  // std::cout<<"rmid:"<<wire.rMid()<<std::endl;
  // std::cout<<"phiend:"<<phiE()<<std::endl;
  // std::cout<<"dphiz:"<<dPhiz()<<std::endl;
  ///dump MC particles
  SmartDataPtr<Event::McParticleCol> mcParticleCol(eventSvc(),
      "/Event/MC/McParticleCol");
  if (!mcParticleCol) {
    std::cout<<"Could not find McParticleCol"<<std::endl;
  }else{
    if(m_debug)std::cout<<"dump m_csvFileMcParticle"<<std::endl;
    Event::McParticleCol::iterator iterMc=mcParticleCol->begin();
    for(;iterMc!=mcParticleCol->end();iterMc++) {
      if(m_mergeRunEventNo){
        m_csvFileMcParticle<<m_iEvent<<",";
      }else{
        m_csvFileMcParticle<<run<<","<<evt<<",";
      }
      m_csvFileMcParticle
        <<(*iterMc)->trackIndex()<<","
        <<(*iterMc)->particleProperty()<<", "
        <<(*iterMc)->statusFlags()<<","
        <<(*iterMc)->primaryParticle()<<","
        <<(*iterMc)->leafParticle()<<","
        <<(*iterMc)->decayFromGenerator()<<","
        <<(*iterMc)->decayInFlight()<<", "
        
        // --- add by liaoyp
        <<(*iterMc)->mother().trackIndex()<<","
        <<(*iterMc)->mother().particleProperty()<<","
        <<(*iterMc)->daughterList().size()<<", "

        <<(*iterMc)->vertexIndex0()<<","
        <<(*iterMc)->vertexIndex1()<<","
        <<(*iterMc)->initialFourMomentum().x()<<","
        <<(*iterMc)->initialFourMomentum().y()<<","
        <<(*iterMc)->initialFourMomentum().z()<<","
        <<(*iterMc)->initialFourMomentum().t()<<","
        <<(*iterMc)->initialPosition().x()<<","
        <<(*iterMc)->initialPosition().y()<<","
        <<(*iterMc)->initialPosition().z()<<","
        <<(*iterMc)->initialPosition().t()<<","
        <<(*iterMc)->finalPosition().x()<<","
        <<(*iterMc)->finalPosition().y()<<","
        <<(*iterMc)->finalPosition().z()<<","
        <<(*iterMc)->finalPosition().t()<<","
        //<<maxTurn[pMc->trackIndex()]//TODO
        <<endl;
    }//end of loop over McParticleCol
  }


  SmartDataPtr<Event::MdcMcHitCol> mdcMcHitCol(eventSvc(),"/Event/MC/MdcMcHitCol");
  // if(m_debug>0)std::cout<<"whether mdcMcHitCol is empty:"<<mdcMcHitCol->size()<<std::endl;
  if(!mdcMcHitCol || 0==mdcMcHitCol->size()){
    if(m_debug>0)std::cout<<"mdcMcHitCol null and size=0"<<std::endl;
  }else{
    MdcMcHitCol::iterator iterMcHit=mdcMcHitCol->begin();
    for(;iterMcHit!=mdcMcHitCol->end();iterMcHit++) {
      int layer=MdcID::layer((*iterMcHit)->identify());
      int cell=MdcID::wire((*iterMcHit)->identify());
      int gid=m_mdcGeomSvc->Wire(layer,cell)->Id();
      int trackPID = (*iterMcHit)->getCurrentTrackPID();
      // cout<<"***trackPID***   "<<trackPID<<endl;
      // cout<<"layer: "<<layer<<endl;
      // cout<<"cell: "<<cell<<endl;

      if(m_mdcMcHitMap[gid]!=nullptr) std::cout<<__LINE__<<" create mdcMcHitCol "<<
        (*iterMcHit)->getDriftDistance()
         <<" "<<m_mdcMcHitMap[gid]->getDriftDistance() <<std::endl;
      if(nullptr==m_mdcMcHitMap[gid]
          ||((*iterMcHit)->getDriftDistance()
            <m_mdcMcHitMap[gid]->getDriftDistance())){
        m_mdcMcHitMap[gid]=(*iterMcHit);
      }

      if(m_mergeRunEventNo){
        m_csvFileMdcMcHit<<m_iEvent<<",";
      }else{
        m_csvFileMdcMcHit<<run<<","<<evt<<",";
      }
      m_csvFileMdcMcHit<<layer<<","
        <<cell<<","
        <<gid<<","
        <<(*iterMcHit)->getTrackIndex()<<","
        <<(*iterMcHit)->getCurrentTrackPID()<<","
        <<(*iterMcHit)->getIsSecondary()<<","
        <<(*iterMcHit)->getPositionX()<<","
        <<(*iterMcHit)->getPositionY()<<","
        <<(*iterMcHit)->getPositionZ()<<","
        <<(*iterMcHit)->getMomentumX()<<","
        <<(*iterMcHit)->getMomentumY()<<","
        <<(*iterMcHit)->getMomentumZ()<<","
        <<(*iterMcHit)->getDriftDistance()<<","
        <<(*iterMcHit)->getDepositEnergy()<<","
        <<(*iterMcHit)->getPositionFlag()<<","
        <<(*iterMcHit)->getFlightLength()<<","
        <<(*iterMcHit)->getCreatorProcess()<<","
        <<(*iterMcHit)->getDigiIdx()<<","
        <<getTurnId(gid)
        <<std::endl;
    }
  }

  ///sort the MdcDigi by gid
  //MdcDigiVec mdcDigiVec;
  MdcDigiVec mdcDigiVec=m_rawDataProviderSvc->getMdcDigiVec(m_getDigiFlag);
  //  std::map<int,MdcDigi*> mdcDigiSortedMap;
  //  MdcDigiCol::iterator iter1=mdcDigiVec.begin();
  //  for(;iter1!=mdcDigiVec.end();iter1++ ) {
  //    int gid = m_mdcGeomSvc->Wire(MdcID::layer((*iter1)->identify()),
  //        MdcID::wire((*iter1)->identify()))->Id();
  //    mdcDigiSortedMap.insert(std::make_pair(gid,(*iter1)));
  //  }
  //}else{
  //}
  if(m_sortHitByGeomId){
    std::sort(mdcDigiVec.begin(),mdcDigiVec.end(),compareDigiId);
  }


  ///Get MdcDigiCol
  //std::map<int,MdcDigi*>::iterator iter=mdcDigiSortedMap.begin();
  //for(;iter!=mdcDigiSortedMap.end();iter++ ) {
  
  MdcDigiVec::iterator iter=mdcDigiVec.begin();
  for(;iter!=mdcDigiVec.end();iter++ ) {
    //MdcDigi* mdcDigi=iter->second;
    MdcDigi* mdcDigi=(*iter);
    unsigned layer=MdcID::layer(mdcDigi->identify());
    unsigned cell=MdcID::wire(mdcDigi->identify());
    int gid = m_mdcGeomSvc->Wire(layer,cell)->Id();
    double T0Walk=m_mdcCalibFunSvc->getT0(layer,cell)
      +m_mdcCalibFunSvc->getTimeWalk(layer,mdcDigi->getChargeChannel());
    double rawDriftTime=RawDataUtil::MdcTime(mdcDigi->getTimeChannel())-m_t0_t-T0Walk;

    double rawDriftDist=m_mdcCalibFunSvc->driftTimeToDist(rawDriftTime,layer,cell,0,0)/10.;//mm to cm
    int lrCalib = 2;//lr unknown
    int adc = mdcDigi->getChargeChannel();
    double rawDriftDistErr=0.1 * m_mdcCalibFunSvc->getSigma(layer,lrCalib,rawDriftDist*10.,0,0,0.*10.,adc); //Calib special resolution mm -> cm

    HepPoint3D eastP = m_mdcGeomSvc->Wire(layer,cell)->Backward()/10.;//east,to cm
    HepPoint3D westP = m_mdcGeomSvc->Wire(layer,cell)->Forward()/10.;//west,to cm
    TVector3 end0(eastP.x(),eastP.y(),eastP.z());
    TVector3 end1(westP.x(),westP.y(),westP.z());
    float middle_x = (end0.x()+end1.x())/2.;
    float middle_y = (end0.y()+end1.y())/2.;
    float middle_z = (end0.z()+end1.z())/2.;

    if(m_mergeRunEventNo){
      m_csvFileDigi<<m_iEvent<<",";
    }else{
      m_csvFileDigi<<run<<","<<evt<<",";
    }

    m_csvFileDigi
      <<mdcDigi->getTrackIndex()<<","
      <<m_mdcGeomSvc->Wire(layer,cell)->Id()<<","
      <<layer<<","
      <<cell<<","
      <<RawDataUtil::MdcTime(mdcDigi->getTimeChannel())<<","
      <<RawDataUtil::MdcCharge(mdcDigi->getChargeChannel())<<","
      <<mdcDigi->getOverflow()<<","
      <<rawDriftTime<<","
      <<rawDriftDist
      <<endl;

    if(m_mergeRunEventNo){
      m_csvFileDigiMc<<m_iEvent<<",";
    }else{
      m_csvFileDigiMc<<run<<","<<evt<<",";
    }
    m_csvFileDigiMc<<mdcDigi->getTrackIndex()<<","
      <<m_mdcGeomSvc->Wire(layer,cell)->Id()<<","<<layer<<","<<cell<<","
      <<RawDataUtil::MdcTime(mdcDigi->getTimeChannel())<<","
      <<RawDataUtil::MdcCharge(mdcDigi->getChargeChannel())<<","
      <<mdcDigi->getOverflow()<<","
      <<rawDriftTime<<","
      <<rawDriftDist<<","
      <<rawDriftDistErr<<",";


    const MdcMcHit* mcHit=m_mdcMcHitMap[gid];

    if(nullptr!=mcHit){
      float PID = mcHit->getCurrentTrackPID();
      if(PID==11){
        m_chargeParticle_t = -1;
      }else if(PID==-11){
        m_chargeParticle_t = 1;
      }else if(PID==13){
        m_chargeParticle_t = -1;
      }else if(PID==-13){
        m_chargeParticle_t = 1;
      }else if(PID>0){
        m_chargeParticle_t = 1;
      }else{
        m_chargeParticle_t = -1;
      }
      Hep3Vector pos(mcHit->getPositionX()/10.,mcHit->getPositionY()/10.,mcHit->getPositionZ()/10.);
      Hep3Vector mom(mcHit->getMomentumX()/1000.,mcHit->getMomentumY()/1000.,mcHit->getMomentumZ()/1000.);
      VFHelix helixTemp(pos,mom,m_chargeParticle_t);
      double radius=fabs(helixTemp.radius());
      double centerX=helixTemp.pivot()[0]+(helixTemp.a()[0]+fabs(helixTemp.radius()))*cos(helixTemp.a()[1]);
      double centerY=helixTemp.pivot()[1]+(helixTemp.a()[0]+fabs(helixTemp.radius()))*sin(helixTemp.a()[1]);
      // HepPoint3D m_IP(0,0,0);
      // helixTemp.pivot(m_IP);
      // double dPhi = 0.0;
      // Hep3Vector posHelix = helixTemp.x();
      // helixposx = posHelix.x();
      // helixposy = posHelix.y();
      // helixposz = posHelix.z();

      // Hep3Vector momentum = helixTemp.momentum();
      // helixe = sqrt(momentum.mag2() + xmass[2] * xmass[2]);
      // helixmomx = helixTemp.momentum().x();
      // helixmomy = helixTemp.momentum().y();
      // helixmomz = helixTemp.momentum().z();

      m_csvFileDigiMc
        <<centerX<<","
        <<centerY<<","
        <<radius<<","
        <<m_chargeParticle_t<<","
        <<mcHit->getCurrentTrackPID()<<","
        <<mcHit->getIsSecondary()<<","
        <<mcHit->getPositionX()/10.<<","//cm
        <<mcHit->getPositionY()/10.<<","
        <<mcHit->getPositionZ()/10.<<","
        <<mcHit->getMomentumX()/1000.<<","//GeV
        <<mcHit->getMomentumY()/1000.<<","
        <<mcHit->getMomentumZ()/1000.<<","
        <<mcHit->getDriftDistance()/10.<<","
        <<mcHit->getDepositEnergy()<<","
        <<mcHit->getPositionFlag()<<","
        <<mcHit->getFlightLength()/10.<<","//cm
        <<mcHit->getCreatorProcess()<<","
        <<getTurnId(gid)<<","
        <<m_t0_t<<","
        <<std::endl;
        // <<helixposx<<","
        // <<helixposy<<","
        // <<helixposz<<","
        // <<helixmomx<<","
        // <<helixmomy<<","
        // <<helixmomz<<","
    }else{
      m_csvFileDigiMc<<-9999<<"," <<-9999<<"," <<-9999<<"," <<-9999<<","
        <<-9999<<"," <<-9999<<"," <<-9999<<"," <<-9999<<"," <<-9999<<","
        <<-9999<<"," <<-9999<<"," <<-9999<<"," <<-9999<<"," <<-9999<<","
        <<-9999<<"," <<-9999<<"," <<-9999<<"," <<std::endl;
    }
  }

  return true;
}//dumpCvsFile


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * *
StatusCode MdcDumpAlg::finalize() {
  MsgStream log(msgSvc(), name());
  log<<MSG::INFO<<"in finalize()"<<endmsg;

  ///close csv files
  if(m_csvFileMcParticle.is_open()) m_csvFileMcParticle.close();
  if(m_csvFileMdcMcHit.is_open()) m_csvFileMdcMcHit.close();
  if(m_csvFileDigi.is_open()) m_csvFileDigi.close();
  if(m_csvFileDigiMc.is_open()) m_csvFileDigiMc.close();

  return StatusCode::SUCCESS;
}

//fill MdcMcHit
void MdcDumpAlg::fillMdcMcHit(){
  if(m_debug) std::cout<<"\tfillMdcMcHit"<<std::endl;
  //bool hasMCHitAtLayer[43];
  int nMCHitPerLayer[43];
  ///dump MC hits to root
  for(int i=0;i<43;i++){
    nMCHitPerLayer[i]=0;
    //hasMCHitAtLayer[i]=false;
  }
  SmartDataPtr<Event::MdcMcHitCol> mdcMcHitCol(eventSvc(),"/Event/MC/MdcMcHitCol");
  if(!mdcMcHitCol || 0==mdcMcHitCol->size()){
    if(m_debug>0)std::cout<<"mdcMcHitCol null and size=0"<<std::endl;
    return;
  }
  TVector3 firstMdcMcHitMom;
  bool isFirstMdcMcHit=true;
  int firstMdcMcHitLayer=999;
  m_nMcHit=mdcMcHitCol->size();


  int firstPdg=1e6;
  int firstPdgLayer=999;
  int iMcHit=0;
  bool isFirstMCHit=true;

  MdcMcHitCol::iterator iterMcHit=mdcMcHitCol->begin();
  for(;iterMcHit!=mdcMcHitCol->end();iterMcHit++) {
    Event::MdcMcHit* mdcMcHit=*iterMcHit;
    int layer=MdcID::layer((*iterMcHit)->identify());
    int cell=MdcID::wire((*iterMcHit)->identify());
    int gid = m_mdcGeomSvc->Wire(layer,cell)->Id();
    int trackPID = (*iterMcHit)->getCurrentTrackPID();
    // cout<<"***trackPID***   "<<trackPID<<endl;
    // cout<<"layer: "<<layer<<endl;
    // cout<<"cell: "<<cell<<endl;
    if(nullptr==m_mdcMcHitMap[gid]
        ||((*iterMcHit)->getDriftDistance()
          <m_mdcMcHitMap[gid]->getDriftDistance())){
      m_mdcMcHitMap[gid]=(*iterMcHit);
    }
    nMCHitPerLayer[layer]++;
    //m_nMCHitPerLayerAll_t[layer]++;
    m_layerMC[iMcHit]=layer;
    m_cellMC[iMcHit]=cell;
    m_driftDistMC[iMcHit]=(*iterMcHit)->getDriftDistance()/10.;//mm2cm
    m_posHitMC[iMcHit][0]=(*iterMcHit)->getPositionX()/10.;
    m_posHitMC[iMcHit][1]=(*iterMcHit)->getPositionY()/10.;
    m_posHitMC[iMcHit][2]=(*iterMcHit)->getPositionZ()/10.;
    m_momHitMC[iMcHit][0]=(*iterMcHit)->getMomentumX()/1000.;//MeV2GeV
    m_momHitMC[iMcHit][1]=(*iterMcHit)->getMomentumY()/1000.;
    m_momHitMC[iMcHit][2]=(*iterMcHit)->getMomentumZ()/1000.;

    HepPoint3D backWard=m_mdcGeomSvc->Wire(layer,cell)->Backward();
    HepPoint3D forWard=m_mdcGeomSvc->Wire(layer,cell)->Forward();
    m_eastEndPoint[iMcHit][0]=backWard.x()/10.;
    m_eastEndPoint[iMcHit][1]=backWard.y()/10.;
    m_eastEndPoint[iMcHit][2]=backWard.z()/10.;
    m_westEndPoint[iMcHit][0]=forWard.x()/10.;
    m_westEndPoint[iMcHit][1]=forWard.y()/10.;
    m_westEndPoint[iMcHit][2]=forWard.z()/10.;

    if (fabs(m_eastEndPoint[iMcHit][2] - m_westEndPoint[iMcHit][2])>1e-6){
      //stereo
      double ratio=fabs(m_posHitMC[iMcHit][2] - m_eastEndPoint[iMcHit][2])
        /fabs(m_westEndPoint[iMcHit][2] - m_eastEndPoint[iMcHit][2]);
      m_pocaOnWireMC[iMcHit][0]=ratio*(m_westEndPoint[iMcHit][0]
          -m_eastEndPoint[iMcHit][0])+m_eastEndPoint[iMcHit][0];
      m_pocaOnWireMC[iMcHit][1]=ratio*(m_westEndPoint[iMcHit][1]
          -m_eastEndPoint[iMcHit][1])+m_eastEndPoint[iMcHit][1];
    }else{
      //axial
      m_pocaOnWireMC[iMcHit][0]=m_eastEndPoint[iMcHit][0];
      m_pocaOnWireMC[iMcHit][1]=m_eastEndPoint[iMcHit][1];
    }
    iMcHit++;

  }//end of mdcMcHitCol

  //fill first hit momentum
  for(int j=0;j<3;j++) m_momFirstHitMC[j]=firstMdcMcHitMom[j];
  m_pFirstHitMC=firstMdcMcHitMom.Mag();
  m_pdgFirstHitMC=firstPdg;
  m_nMCHitEvt=iMcHit;
  return;
}//end of fillMdcMcHit

void MdcDumpAlg::fillMdcDigi(){
  if(m_isDst) return;
  if(m_debug) std::cout<<"\tfillMdcDigi"<<std::endl;

  HepLorentzVector p4;
  

  double pt,mc_px,mc_py,mc_pz,costheta;
  double mc_vx0,mc_vy0,mc_vz0;
  double mcHelixX,mcHelixY,mcHelixZ;
  double mcHelixp,mcHelixpx,mcHelixpy,mcHelixpz;
  double energy;
  HepLorentzVector mcHelixp4;
  int mc_charge, particleProperty;
  HepPoint3D m_IP(0,0,0);
  // int trackIndex = 0;

  SmartDataPtr<Event::McParticleCol> mcParticleCol(eventSvc(),
      "/Event/MC/McParticleCol");
  if(!mcParticleCol) return;
  Event::McParticleCol::iterator iterMc=mcParticleCol->begin();
  for(;iterMc!=mcParticleCol->end();iterMc++) {
    particleProperty = (*iterMc)->particleProperty();
    int mcPartTrackId = (*iterMc)->trackIndex();

    p4 = (*iterMc)->initialFourMomentum();
    pt = p4.perp();
    mc_px = (*iterMc)->initialFourMomentum().x();
    mc_py = (*iterMc)->initialFourMomentum().y();
    mc_pz = (*iterMc)->initialFourMomentum().z();
    
    costheta = p4.cosTheta();
    mc_vx0 = (*iterMc)->initialPosition().x();
    mc_vy0 = (*iterMc)->initialPosition().y();
    mc_vz0 = (*iterMc)->initialPosition().z();
    // trackIndex = mcPartTrackId;
  }
  m_pt = pt;
  m_costheta = costheta;

  // std::cout << "---------------MC_info---------------" << std::endl;
  // std::cout<<"mc_px: "<<mc_px<<", "<<"mc_py: "<<mc_py<<", "<<"mc_pz: "<<mc_pz<<std::endl;
  // std::cout<<"mc_x0: "<<mc_vx0<<", "<<"mc_y0: "<<mc_vy0<<", "<<"mc_z0: "<<mc_vz0<<std::endl;

  if(particleProperty==11){
      mc_charge = -1;
    }else if(particleProperty==-11){
      mc_charge = 1;
    }else if(particleProperty==13){
      mc_charge = -1;
    }else if(particleProperty==-13){
      mc_charge = 1;
    }else if(particleProperty>0){
      mc_charge = 1;
    }else{
      mc_charge = -1;
    }

  Hep3Vector momMC(mc_px, mc_py, mc_pz);
  HepPoint3D posMC(mc_vx0, mc_vy0, mc_vz0);
  VFHelix helixIPMC(posMC, momMC, mc_charge);
  helixIPMC.pivot(m_IP);
  m_d0MC = helixIPMC.a()[0];
  // std::cout << "mc_d0:" << m_d0MC << std::endl;
  double dPhi = 0.0;
  Hep3Vector posHelix = helixIPMC.x(dPhi);
  m_vertexMC[0] = posHelix.x();
  m_vertexMC[1] = posHelix.y();
  m_vertexMC[2] = posHelix.z();
  // std::cout << "x0: " << m_vertexMC[0] << ", " << "y0: " << m_vertexMC[1] << ", " << "z0: " << m_vertexMC[2] << std::endl;

  Hep3Vector momentum = helixIPMC.momentum();
  m_p4MC[0] = sqrt(momentum.mag2() + xmass[2] * xmass[2]);
  m_p4MC[1]=helixIPMC.momentum().x();
  m_p4MC[2]=helixIPMC.momentum().y();
  m_p4MC[3]=helixIPMC.momentum().z();
  
  std::cout << "mc_d0:" << m_d0MC <<", "<< "mc_E: " << m_p4MC[0] << ", " << "mc_px: " << m_p4MC[1] << ", " << "mc_py: " << m_p4MC[2] << ", " << "mc_pz: " << m_p4MC[3] << std::endl;
  // for(int i=0;i<5;i++){
  //   m_helixMCEvt[i]=helixIPMC.a()[i];
  // }
  // m_pMC=helixIPMC.momentum().mag();
  // m_ptMC=helixIPMC.momentum().perp();
  // m_momMC[0]=helixIPMC.momentum()[0];
  // m_momMC[1]=helixIPMC.momentum()[1];
  // m_momMC[2]=helixIPMC.momentum()[2];
  
  // m_cosThetaMCEvt=helixIPMC.momentum().cosTheta();
  
  // VFHelix helixIP(HepPoint3D(0,0,0), mc_mom, recMdcTrack->err());
  // helixIP.pivot(m_IP);
  // for(int j=0;j<5;j++){m_helixIP[j]=helixIP.a()[j];}
  // m_d0IP=helixIP.a()[0];
  // m_phi0IP=helixIP.a()[1];
  // m_z0IP=helixIP.a()[3];
  // m_pIP=helixIP.momentum().mag();
  
  // m_trackIndex = trackIndex;

  int nDigiPerLayer[43];
  int nDigiSignalPerLayer[43];
  for(int i=0;i<43;i++){
    nDigiPerLayer[i]=0;
    nDigiSignalPerLayer[i]=0;
  }

  int nSignalDigi=0;
  ///Get MDCDigiCol
  MdcDigiVec mdcDigiVec=m_rawDataProviderSvc->getMdcDigiVec(m_getDigiFlag);
  if(mdcDigiVec.size()<=0) {
    // std::cout << "NOTRACK?" << std::endl;
    return;
  }

  //get mcParticle track id map
  std::map<int,int> nHitOnMcParticle;
  m_mdcTrackUtil->getNHitOnMcParticle(mdcDigiVec,nHitOnMcParticle);
  std::map<int,int>::iterator nHitOnMcParticleIt;
  
  for(nHitOnMcParticleIt=nHitOnMcParticle.begin();
      nHitOnMcParticleIt!=nHitOnMcParticle.end();nHitOnMcParticleIt++){
    mcPartId=(*nHitOnMcParticleIt).first;
    mcPartHits=(*nHitOnMcParticleIt).second;
    m_mcPartHits=mcPartHits;
    cout<<"nHitOnMcParticle: "<<mcPartId<<","<<mcPartHits<<endl;
  }

  int iDigi=0;
  int nDigiOuter=0;
  m_nDigi=mdcDigiVec.size();

  // std::vector<int> digi_pos;
  // std::vector<int> digi_neg;

  MdcDigiCol::iterator iter=mdcDigiVec.begin();
  for(;iter!=mdcDigiVec.end();iter++,iDigi++){
    unsigned layer=MdcID::layer((*iter)->identify());
    unsigned cell=MdcID::wire((*iter)->identify());
    int gid = m_mdcGeomSvc->Wire(layer,cell)->Id();
    // int trackindex_mdcdigi = (*iter)->getTrackIndex();
    // if(trackindex_mdcdigi>=1000) trackindex_mdcdigi-=1000;
    // if(trackindex_mdcdigi != trackIndex && trackindex_mdcdigi > 0){
    //   std::cout<<"Pass this event!!!"<<std::endl;
    //   return;
    // }
    m_digiLayer[iDigi]=layer;
    m_digiCell[iDigi]=cell;
    m_digiTrackIndex[iDigi]=(*iter)->getTrackIndex();
    // if(m_debug)std::cout<<"layer "<<layer<<","<<cell<<" "<<gid<<" mcTkId "<<m_digiTrackIndex<<std::endl;
    m_digiRawTime[iDigi]=RawDataUtil::MdcTime((*iter)->getTimeChannel());
    m_digiRawCharge[iDigi]=RawDataUtil::MdcCharge((*iter)->getChargeChannel());
  }
  // m_nDigi_pos211=digi_pos211.size();
  // m_nDigi_neg211=digi_neg211.size();
  // for(int i=0;i<m_nDigi_pos211;i++){
  //   m_digi_pos211[i]=digi_pos211[i];
  // }
  // for(int i=0;i<m_nDigi_neg211;i++){
  //   m_digi_neg211[i]=digi_neg211[i];
  // }
  return;
}

void MdcDumpAlg::getEventInfo(){
  if(m_debug) std::cout<<"\tgetEventInfo"<<std::endl;
  SmartDataPtr<Event::McParticleCol> mcParticleCol(eventSvc(),
      "/Event/MC/McParticleCol");
  if(!mcParticleCol) return;
  Event::McParticleCol::iterator iterMc=mcParticleCol->begin();
  for(;iterMc!=mcParticleCol->end();iterMc++) {
    McParticle* mcParticle=(*iterMc);
    if(!mcParticle->primaryParticle()) return;
    HepPoint3D posMC(mcParticle->initialPosition().x()/10.,
        mcParticle->initialPosition().y()/10.,mcParticle->initialPosition().z()/10.);
    m_t0Truth_t=mcParticle->initialPosition().t();

    int pid;
    m_mdcTrackUtil->getParticleProperty(mcParticle,pid,m_chargeParticle_t);
    // Hep3Vector momMC(mcParticle->initialFourMomentum().x(),
    //    mcParticle->initialFourMomentum().y(),
    //    mcParticle->initialFourMomentum().z());
    // int charge=getChargeFromPID(mcParticle->particleProperty());
    // VFHelix helixIPMC(posMC,momMC,charge);
    // helixIPMC.pivot(m_IP);
    // for(int i=0;i<5;i++){
    //  m_helixMCEvt[i]=helixIPMC.a()[i];
    // }
    // m_pMC=helixIPMC.momentum().mag();
    // m_ptMC=helixIPMC.momentum().perp();
    // m_momMC[0]=helixIPMC.momentum()[0];
    // m_momMC[1]=helixIPMC.momentum()[1];
    // m_momMC[2]=helixIPMC.momentum()[2];
    // m_cosThetaMCEvt=helixIPMC.momentum().cosTheta();
    // m_chargeMC=m_chargeMcParticle_t;
    // m_singleTrackPdgMC=mcParticle->particleProperty();
  }

  //---------------------------------------
  ///fillRandomTrg
  //// retrieve trigger data for physics analysis
  //SmartDataPtr<TrigData> trigData(eventSvc(),EventModel::Trig::TrigData);
  //if (!trigData) {
  //  log << MSG::FATAL << "Could not find Trigger Data for physics analysis" << endmsg;
  //  return StatusCode::FAILURE;
  //}
  ////std::cout << "Trigger conditions: " << std::endl;
  //int trigChannel_9 = trigData->getTrigChannel(9);
  //

  if(m_debug) std::cout<<"\tfillRandomTrg"<<std::endl;
  m_isRandomTrg_t=false;
  SmartDataPtr<HltInf> hlt(eventSvc(),"/Event/Hlt/HltInf");
  if(!hlt) {
    std::cout << "Could not find Event HltInf (try DstHltInf now)" << std::endl;
    SmartDataPtr<DstHltInf> hltDst(eventSvc(),"/Event/Hlt/DstHltInf");
    if(!hltDst){
      std::cout << "Could not find Event DstHltInf too ( please re-generate data)" << std::endl;
      //return StatusCode::FAILURE;
    }else{
      hlt=hltDst;
    }
  }else{
    string s("RandomTrg");
    m_isRandomTrg_t = hlt->isType(s);
  }

  //-------------------------------
  //fill vertex
  if(m_debug) std::cout<<"\tfillVertex"<<std::endl;
  ///get IP
  HepPoint3D m_IP(0,0,0);
  IVertexDbSvc*  iVertexDbSvc;
  StatusCode sc;
  sc = Gaudi::svcLocator()->service("VertexDbSvc", iVertexDbSvc);
  if(iVertexDbSvc->isVertexValid()){
    double* dbv=iVertexDbSvc->PrimaryVertex();
    double* vv=iVertexDbSvc->SigmaPrimaryVertex();
    m_IP.setX(dbv[0]);
    m_IP.setY(dbv[1]);
    m_IP.setZ(dbv[2]);
  }

  //-------------------------------
  //fill RecEstTime
  if(m_debug) std::cout<<"\tfillRecEsTime"<<std::endl;
  ///Read RecEsTimeCol
  m_t0Stat_t=-1;
  m_t0_t=-1;
  
  SmartDataPtr<RecEsTimeCol> recEsTimeCol(eventSvc(),"/Event/Recon/RecEsTimeCol");
  if(recEsTimeCol){
    if(0!=recEsTimeCol->size()){
      RecEsTimeCol::iterator itRecEsTimeCol=recEsTimeCol->begin();
      if(recEsTimeCol->end()!=itRecEsTimeCol){
        m_t0_t=(*itRecEsTimeCol)->getTest();
        m_t0Stat_t=(*itRecEsTimeCol)->getStat();
      }
    }
  }

  if(m_tupleEvt){
    m_t0Evt = m_t0_t;
    m_t0TruthEvt = m_t0Truth_t;
  }

  return;
}//end of fillEvent


//fill RecEvent
void MdcDumpAlg::fillRecEvent(){
  if(m_isRtraw) return;
  if(m_debug) std::cout<<"\tfillRecEvent "<<std::endl;

  ///Read EvtRecTrack
  SmartDataPtr<EvtRecEvent> evtRecEvent(eventSvc(),EventModel::EvtRec::EvtRecEvent);
  if(!evtRecEvent) return;
  m_totalCharged=evtRecEvent->totalCharged();
  SmartDataPtr<EvtRecTrackCol> evtRecTrkCol(eventSvc(),EventModel::EvtRec::EvtRecTrackCol);
  if(!evtRecTrkCol||0==evtRecTrkCol->size()) return;
  if(m_debug)std::cout<<"evtRecTrkCol->size="<<evtRecTrkCol->size()<<std::endl;


  ///Get MDCDigiCol
  MdcDigiVec mdcDigiVec=m_rawDataProviderSvc->getMdcDigiVec(m_getDigiFlag);

  //Get RecMdcTrackCol
  SmartDataPtr<RecMdcTrackCol> recMdcTrackCol(eventSvc(),
      "/Event/Recon/RecMdcTrackCol");
  if(!recMdcTrackCol || (0==recMdcTrackCol->size()) ){
    if(m_debug) std::cout<<"Could not find RecMdcTrackCol"<<std::endl;
    return;
  }else{

    std::map<int,int> nHitOnMcParticle;
    std::map<int,int>::iterator nHitOnMcParticleIt;
    m_mdcTrackUtil->getNHitOnMcParticle(mdcDigiVec,nHitOnMcParticle);
    int n_mcPartId;
    for(nHitOnMcParticleIt=nHitOnMcParticle.begin();
      nHitOnMcParticleIt!=nHitOnMcParticle.end();nHitOnMcParticleIt++){
      n_mcPartId=(*nHitOnMcParticleIt).first;
    // int nmcPartHits=(*nHitOnMcParticleIt).second;
    // m_mcPartHits=mcPartHits;
    // cout<<"nHitOnMcParticle: "<<mcPartId<<","<<mcPartHits<<endl;
  }

    
    m_mdcTrackUtil->getNHitOnRecMdcTrack(mdcDigiVec,recMdcTrackCol,m_nHotOfMcTk,m_nAxialHotOfMcTk,1);
    std::map<int,std::map<int,int> >::iterator it;

    // if(m_debug){
    //   std::map<int, std::map<int, int> >::iterator itOuter;
    //   for (itOuter = m_nHotOfMcTk.begin();itOuter != m_nHotOfMcTk.end(); ++itOuter) {
    //     cout<<" rectrackid "<<itOuter->first<<endl;

    //     std::map<int, int>& innerMap = itOuter->second;

    //     if (innerMap.size() >= 2) {
    //         std::map<int, int>::iterator itInner = innerMap.begin();
    //         for (; itInner != innerMap.end(); ++itInner) {
    //             int key = itInner->first;
    //             int value = itInner->second;
    //             cout << "mc_particle _id: " << key << ", nHot: " << value << endl;
    //         }
    //     }
    //   }
    // }
    
    
    m_nTracks = recMdcTrackCol->size();

    RecMdcTrackCol::iterator itRec=recMdcTrackCol->begin();
    for(;itRec!=recMdcTrackCol->end();++itRec){
      // cout<<"line:"<<__LINE__<<"3 recMdcTrackCol"<<endl;
      int myRecTrackId=(*itRec)->trackId();
      std::cout<<"recMdcTrackId: "<<myRecTrackId<<std::endl;
      
      for(it=m_nHotOfMcTk.begin();it!=m_nHotOfMcTk.end(); it++){
        // cout<<"line:"<<__LINE__<<"2 m_nHotOfMcTk"<<endl;
        int recMdcTrackId=(*it).first;
        std::cout<<"trackId: "<<recMdcTrackId<<std::endl;

        if(recMdcTrackId == myRecTrackId){
          // int charge  = (*itRec)->charge();
          // cout<<"current charge:"<<charge<<endl;
    
          std::map<int,int> trackMap=(*it).second;
          std::map<int,int>::iterator trackMapIt=trackMap.begin();

          m_nRecHits = 0;
          for(;trackMapIt!=trackMap.end();++trackMapIt){
            
            int rec_mcPartId=(*trackMapIt).first;
            int rec_mcPartHits=(*trackMapIt).second;

            if(rec_mcPartId==n_mcPartId){
              m_nRecPartHits = rec_mcPartHits;
              // std::cout<<"nRecPartHits: "<<m_nRecPartHits<std::endl;
            }

            m_nRecHits += rec_mcPartHits;
          }
 
        }
      }    
    }          
    // if(static_cast<int>(m_nRecPartHits) != static_cast<int>(m_nRecHits)){
    //   std:cout<<"FOUND!!!!!"<std::endl;
    // }
  }//add by Liyan
  //end of get RecMdcTrackCol map to mcTkId
  
  // RecKalTrackCol::iterator itKal=recKalTrackCol->begin();
  // for(;itKal!=recKalTrackCol->end();++itKal){

  // }

  // SmartDataPtr<RecMdcKalTrackCol> mdcKalTracks(eventSvc(),"/Event/Recon/RecMdcKalTrackCol");
  // if( mdcKalTracks )
  //   {
  //     std::cout<< "MdcKalTrackCol retrieved of size "<< mdcKalTracks->size() << std::endl;
  //     // for(RecMdcKalTrackCol::const_iterator it = mdcKalTracks->begin(); it != mdcKalTracks->end(); it++)
  //     // m_navigator->addIdLink( (*it)->trackId(), *it );
  //   }
  // else
  //   {
  //     std::cout<< "Unable to retrieve RecMdcTrackCol" << std::endl;
  //   }
  



  //loop over EvtRecTrack
  int iEvtRecTrkCol=0;
  
  double vx0,vy0,vz0,size;
  int count_MdcValid=0;
  int count_KalValid=0;
  for(EvtRecTrackIterator itTrk=evtRecTrkCol->begin(); itTrk!=evtRecTrkCol->end(); itTrk++){
      if(!(*itTrk)->isMdcTrackValid()) {
        continue;
      }
      
    //  get RecMdcTrack
    RecMdcTrack* recMdcTrack=(*itTrk)->mdcTrack();
    m_isMdcTrackValid = (*itTrk)->isMdcTrackValid();
    m_isMdcKalTrackValid = (*itTrk)->isMdcKalTrackValid();


    count_MdcValid += 1;
    // std::cout<< "******mdcTrkValid+1 !"<<std::endl;
    fillRecMdcTrack(recMdcTrack);
     

     HepLorentzVector Kalman_p4;
     RecMdcKalTrack* recMdcKalTrack=(*itTrk)->mdcKalTrack();
     std::cout<< "recMdcKalTrack: "<<recMdcKalTrack<<std::endl;

     std::cout<< "isKalValid: "<<(*itTrk)->isMdcKalTrackValid()<<std::endl;

     if(0!=recMdcKalTrack && nullptr!=recMdcKalTrack && (*itTrk)->isMdcKalTrackValid()){
          // m_isMdcKalTrackValid = (*itTrk)->isMdcKalTrackValid();
          count_KalValid += 1;
          // std::cout<< "******kalTrkValid+1 !"<<std::endl;
          fillMdcKalTrack(recMdcKalTrack);
          m_cosKal = cos(recMdcKalTrack->theta());

          m_vertexKal[0]=recMdcKalTrack->x();//cm
          m_vertexKal[1]=recMdcKalTrack->y();
          m_vertexKal[2]=recMdcKalTrack->z();
          // std::cout << "-------------Kalman_info-------------" << std::endl;
          // std::cout<<"x0: "<<m_vertexKal[0]<<", "<<"y0: "<<m_vertexKal[1]<<", "<<"z0: "<<m_vertexKal[2]<<std::endl;

          Kalman_p4 = recMdcKalTrack->p4(xmass[2]);
          m_p4Kal[0] = Kalman_p4.t();//GeV
          m_p4Kal[1] = Kalman_p4.px();
          m_p4Kal[2] = Kalman_p4.py();
          m_p4Kal[3] = Kalman_p4.pz();
    //       std::cout << "Kal_d0:" << m_d0Kal <<", "<< "Kal_E: " << m_p4Kal[0] <<", " << "Kal_px: " << m_p4Kal[1] << ", " << "Kal_py: " << m_p4Kal[2] << ", "<< "Kal_pz: " << m_p4Kal[3] << std::endl;
       
       
     }
     


    // m_isMdcKalTrackValid = (*itTrk)->isMdcKalTrackValid();
    // std::cout<<"KalmanValid??? : "<< m_isMdcKalTrackValid<<std::endl;
    //  if(m_debug) std::cout<<" iEvtRecTrkCol "<<iEvtRecTrkCol++<<" recMdcTrack valid "<<(*itTrk)->isMdcTrackValid()<<" recMdcKalTrack "
    //    <<(*itTrk)->isMdcKalTrackValid()
    //      <<" isMdcDedxValid () "<< (*itTrk)->isMdcDedxValid()
    //      <<" isTofTrackValid () "<< (*itTrk)->isTofTrackValid()
    //      <<" isEmcShowerValid () "<< (*itTrk)->isEmcShowerValid()
    //      <<" isMucTrackValid () "<< (*itTrk)->isMucTrackValid()
    //      <<" isExtTrackValid () "<< (*itTrk)->isExtTrackValid()
    //      <<std::endl;
     //if(m_tuple && ((nullptr != recMdcTrack) || (nullptr!=recMdcKalTrack)) ) m_tuple->write();
   }//end loop over EvtRecTrackCol
    // std::cout<<"count_MdcValid:"<<count_MdcValid<<endl;
    // std::cout<<"count_KalValid:"<<count_KalValid<<endl;

    m_count_MdcValid = count_MdcValid;
    m_count_KalValid = count_KalValid;
    StatusCode sc;
    sc =  m_tuple->write();


}//fillRecEvent

void MdcDumpAlg::fillRecMdcTrack(RecMdcTrack* recMdcTrack){
  if(m_isRtraw) return;

  m_run=m_run_t;
  m_evt=m_evt_t;
  m_t0Stat=m_t0Stat_t;
  m_t0=m_t0_t;
  m_t0Truth=m_t0Truth_t;
  m_isRandomTrg=m_isRandomTrg_t;
  m_nTrack=m_nTrack_t;

  //Truth track
  //fillMatchedMCParticleByCharge(recMdcTrack->charge());

  ///Mdc track
  //Mdc track at IP

  VFHelix helixIP(HepPoint3D(0,0,0),recMdcTrack->helix(),recMdcTrack->err());
  helixIP.pivot(m_IP);
  for(int j=0;j<5;j++){m_helixIP[j]=helixIP.a()[j];}
  m_d0IP=helixIP.a()[0];
  // std::cout<<"recMdcTrk_d0:"<<m_d0IP<<std::endl;
  m_phi0IP=helixIP.a()[1];
  m_z0IP=helixIP.a()[3];
  m_pIP=helixIP.momentum().mag();

  m_trackId=recMdcTrack->trackId();
  // std::cout<<"recMdcTrk_trkId:"<<m_trackId<<std::endl;
  if(m_debug)std::cout<<"trackId: "<<m_trackId<<std::endl;
  for(int i=0;i<5;i++) m_helix[i]=recMdcTrack->helix()[i];
  m_charge=recMdcTrack->charge();
  m_pxy=recMdcTrack->pxy();
  m_px=recMdcTrack->px();
  m_py=recMdcTrack->py();
  m_pz=recMdcTrack->pz();
  m_p=recMdcTrack->p();
  m_theta=recMdcTrack->theta();
  m_phi=recMdcTrack->phi();
  m_x=recMdcTrack->x();
  m_y=recMdcTrack->y();
  m_z=recMdcTrack->z();
  m_r=recMdcTrack->r();
  m_tkStat=recMdcTrack->stat();
  m_chi2=recMdcTrack->chi2();
  // if(m_debug)std::cout<<"chi2: "<<m_chi2<<std::endl;
  m_ndof=recMdcTrack->ndof();
  for(int i=0;i<15;i++) m_err[i]=recMdcTrack->err(i);
 
  m_nHits=recMdcTrack->getNhits();
  // if(m_debug)std::cout<<"Mdc_nHits: "<<m_nHits<<std::endl;
  m_nSter=recMdcTrack->nster();
  m_nLayer=recMdcTrack->nlayer();
  m_vx0=recMdcTrack->getVX0();
  m_vy0=recMdcTrack->getVY0();
  m_vz0=recMdcTrack->getVZ0();
  m_fiTerm=recMdcTrack->getFiTerm();

  HitRefVec hits=recMdcTrack->getVecHits();
  HitRefVec::iterator itHit=hits.begin();
  for(int j=0;itHit!=hits.end();++itHit,++j) {
    RecMdcHit* hit=(*itHit);
    m_hitId[j]=hit->getId();
    m_trkId[j]=hit->getTrkId();
    int layer=MdcID::layer(hit->getMdcId());
    int cell=MdcID::wire(hit->getMdcId());
    int gid=m_mdcGeomSvc->Wire(layer,cell)->Id();
    // std::cout<<"layer_cellMdc: "<<layer<<","<<cell<<std::endl;
    // std::cout<<"gidMdc: "<< gid <<std::endl;
    // m_gid[j]=gid;
    m_layer[j]=layer;
    m_cell[j]=cell;
    // if(m_charge>0){
    //   m_recgid_pos211[j]=gid;
    // }
    // else if(m_charge<0){
    //   m_recgid_neg211[j]=gid;
    // }
    m_isGrouped[j]=hit->isGrouped();//?
    m_ddl[j]=hit->getDriftDistLeft();
    m_ddr[j]=hit->getDriftDistRight();
    m_errddl[j]=hit->getErrDriftDistLeft();
    m_errddr[j]=hit->getErrDriftDistRight();
    m_chi2add[j]=hit->getChisqAdd();
    m_lr[j]=hit->getFlagLR();
    m_hitStat[j]=hit->getStat();
    m_mdcID[j]=hit->getMdcId();
    m_rawTime[j]=hit->getTdc();
    m_rawCharge[j]=hit->getAdc();
    m_driftTime[j]=hit->getDriftT();
    m_doca[j]=hit->getDoca();
    if(nullptr!=m_mdcMcHitMap[gid]){
      m_docaMC[j]=m_mdcMcHitMap[gid]->getDriftDistance();
    }
    m_entra[j]=hit->getEntra();
    m_zHit[j]=hit->getZhit();
    m_fltLen[j]=hit->getFltLen();
    m_turnIdMC[j]=getTurnId(gid);

  }//end of loop over RecMdcHit
  return;
}//end of fillRecMdcTrack

void MdcDumpAlg::fillMdcKalTrack(RecMdcKalTrack* mdcKalTrack){
  // if(m_debug) std::cout<<"*********fillMdcKalTrack*********" <<std::endl;
  if(nullptr==mdcKalTrack) return;
  
  //loop over MdcKalTrack
  for(int pidIndex=0;pidIndex<5;pidIndex++){
    DstMdcKalTrack* dstMdcKalTrack=dynamic_cast<DstMdcKalTrack*> (mdcKalTrack);
    HepVector zHelix=dstMdcKalTrack->getZHelix(pidIndex);
    HepVector fHelix=dstMdcKalTrack->getFHelix(pidIndex);
    VFHelix zHelixIPKal(HepPoint3D(0,0,0),zHelix,dstMdcKalTrack->getZError(pidIndex));
    VFHelix fHelixIPKal(HepPoint3D(0,0,0),fHelix,dstMdcKalTrack->getFError(pidIndex));
    zHelixIPKal.pivot(m_IP);
    for(int j=0;j<5;j++){
      m_zHelixKal[pidIndex][j]=zHelix[j];
      m_fHelixKal[pidIndex][j]=fHelix[j];
      m_helixIPKal[pidIndex][j]=zHelixIPKal.a()[j];
    }
    m_d0IPKal[pidIndex]=zHelixIPKal.a()[0];
    if(pidIndex==2){
      m_d0Kal = m_d0IPKal[pidIndex];
      // std::cout << "Kal_d0:" << m_d0Kal << std::endl;
    }
    // std::cout << "d0Kal:" << m_d0IPKal[pidIndex] << std::endl;
    m_phi0IPKal[pidIndex]=zHelixIPKal.a()[1];
    m_z0IPKal[pidIndex]=zHelixIPKal.a()[3];
    m_pIPKal[pidIndex]=zHelixIPKal.momentum().mag();
    HepSymMatrix eaKal=zHelixIPKal.Ea();
    int k=0;
    for(int ie=0;ie<5;ie++){
      for(int je=ie;je<5;je++){
        m_errmatIPKal[pidIndex][k++]=eaKal[ie][je];
        if(ie>je) continue;
      }
    }
    m_pFHelixKal[pidIndex]=fHelixIPKal.momentum().mag();

    //get helix seg
    HelixSegRefVec helixSegRefVec=mdcKalTrack->getVecHelixSegs(pidIndex);
    if(pidIndex==2){
      m_nHitKal= helixSegRefVec.size();
      std::cout <<"Kal_nHits: " << m_nHitKal << std::endl;
    }
    HelixSegRefVec::iterator hitRefVecIter=helixSegRefVec.begin();
    int iHit=0;
    for(;hitRefVecIter!=helixSegRefVec.end();hitRefVecIter++){
      m_layerKal[iHit]=MdcID::layer((*hitRefVecIter)->getMdcId());
      m_cellKal[iHit]=MdcID::wire((*hitRefVecIter)->getMdcId());
      // m_gidKal[iHit]=m_mdcGeomSvc->Wire(m_layerKal[iHit],m_cellKal[iHit])->Id();
      // std::cout<<"layer_cellKal: "<<m_layerKal[iHit]<<","<<m_cellKal[iHit]<<std::endl;
      m_driftDistKal[iHit]=(*hitRefVecIter)->getDD();
      m_docaInclKal[iHit]=(*hitRefVecIter)->getDocaIncl();
      m_docaExclKal[iHit]=(*hitRefVecIter)->getDocaExcl();
      m_eAngleKal[iHit]=(*hitRefVecIter)->getEntra()/M_PI;
      iHit++;
    }//end of loop over helixSeg
    // std::cout <<"Hits used: " << m_nHitKal << std::endl;
  }//end of loop over kalman pid
  return;
}//end of fillMdcKalTrack

///get turn id map
int MdcDumpAlg::getTurnId(int gid){
  int turnId=-999;

  //get turnId by gid
  std::map<unsigned int,int>::iterator turnIdMapIt;
  turnIdMapIt=m_turnIdMap.find(gid);
  if(turnIdMapIt!=m_turnIdMap.end()){
    turnId=turnIdMapIt->second;
  }
  return turnId;
}//end of getTurnId
