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
  declareProperty("csvFileName",          m_csvFileName ="data.csv");
  declareProperty("maxBatchSize",         m_maxBatchSize=50000);
  declareProperty("isRtraw",              m_isRtraw=false);
  declareProperty("isDst",                m_isDst=false);
  declareProperty("isRec",                m_isRec=true);
  declareProperty("getDigiFlag",          m_getDigiFlag = 0);
  declareProperty("firstEvent",           m_firstEvent=-999);
  declareProperty("skipEvent",            m_skipEvent=-999);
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
  if(m_csvFile.is_open())m_csvFile.close();

  stringstream fName;
  string temp=m_csvFileName.substr(0,m_csvFileName.rfind("."));
  fName.str("");
  fName<<temp<<"_"<<m_iFile<<".csv";
  m_csvFile.open(fName.str().c_str(),ios::out);
  if(!m_csvFile.is_open()) {
    std::cout<<"failed to open "<<m_csvFileName<<std::endl;
    return false;
  }else{
    std::cout<<"open new file:"<<fName.str()<<std::endl;
  }

  m_csvFile<<"run,event,trackIndex,particle,isSignal,gid,wire,loclayer,glblayer,sprlayer,rawDriftDist,rawDriftDistErr,"
                  "middle_x,middle_y,middle_z,posx,posy,posz,momx,momy,momz,initialFourMomentumx,initialFourMomentumy,initialFourMomentumz,"
                  "initialPositionx,initialPositiony,initialPositionz,"<<std::endl;


  m_iFile++;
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

  ///dump MC particles
  std::unordered_map<int, std::array<double, 6>> mcParticleMap;
  SmartDataPtr<Event::McParticleCol> mcParticleCol(eventSvc(),
      "/Event/MC/McParticleCol");
  if (!mcParticleCol) {
    std::cout<<"Could not find McParticleCol"<<std::endl;
  }else{
    if(m_debug)std::cout<<"dump McParticle"<<std::endl;
    Event::McParticleCol::iterator iterMc=mcParticleCol->begin();
    for(;iterMc!=mcParticleCol->end();iterMc++) {
      int trkindex = (*iterMc)->trackIndex();
      mcParticleMap[trkindex] = {
        (*iterMc)->initialPosition().x(),
        (*iterMc)->initialPosition().y(),
        (*iterMc)->initialPosition().z(),
        (*iterMc)->initialFourMomentum().x(),
        (*iterMc)->initialFourMomentum().y(),
        (*iterMc)->initialFourMomentum().z()
      };
    }//end of loop over McParticleCol
  }

  ///Get MdcDigiCol
  MdcDigiVec mdcDigiVec=m_rawDataProviderSvc->getMdcDigiVec(m_getDigiFlag);  
  MdcDigiVec::iterator iter=mdcDigiVec.begin();
  for(;iter!=mdcDigiVec.end();iter++ ) {
    MdcDigi* mdcDigi=(*iter);
    int trkIndex = mdcDigi->getTrackIndex();
    int isSignal = 0;
    if(trkIndex>=0){isSignal = 1;}else{isSignal = 0;}
    unsigned glblayer=MdcID::layer(mdcDigi->identify());
    unsigned wire=MdcID::wire(mdcDigi->identify());
    int gid = m_mdcGeomSvc->Wire(glblayer,wire)->Id();
    int sprlayer = m_mdcGeomSvc->SuperLayer(gid)->Id();
    int loclayer = glblayer % 4;

    double T0Walk=m_mdcCalibFunSvc->getT0(glblayer,wire)
      +m_mdcCalibFunSvc->getTimeWalk(glblayer,mdcDigi->getChargeChannel());
    double rawDriftTime=RawDataUtil::MdcTime(mdcDigi->getTimeChannel())-m_t0_t-T0Walk;

    double rawDriftDist=m_mdcCalibFunSvc->driftTimeToDist(rawDriftTime,glblayer,wire,0,0)/10.;//mm to cm
    int lrCalib = 2;//lr unknown
    int adc = mdcDigi->getChargeChannel();
    double rawDriftDistErr=0.1 * m_mdcCalibFunSvc->getSigma(glblayer,lrCalib,rawDriftDist*10.,0,0,0.*10.,adc); //Calib special resolution mm -> cm

    HepPoint3D eastP = m_mdcGeomSvc->Wire(glblayer,wire)->Backward()/10.;//east,to cm
    HepPoint3D westP = m_mdcGeomSvc->Wire(glblayer,wire)->Forward()/10.;//west,to cm
    TVector3 end0(eastP.x(),eastP.y(),eastP.z());
    TVector3 end1(westP.x(),westP.y(),westP.z());
    float middle_x = (end0.x()+end1.x())/2.;
    float middle_y = (end0.y()+end1.y())/2.;
    float middle_z = (end0.z()+end1.z())/2.;

    //Get McHit
    float  PID  = -999;
    double posx = -999;
    double posy = -999;
    double posz = -999;
    double momx = -999;
    double momy = -999;
    double momz = -999;
    const MdcMcHit* mcHit=m_mdcMcHitMap[gid];
    if(nullptr!=mcHit){
      PID = mcHit->getCurrentTrackPID();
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
      posx = mcHit->getPositionX()/10.; //cm
      posy = mcHit->getPositionY()/10.;
      posz = mcHit->getPositionZ()/10.;
      momx = mcHit->getMomentumX()/1000.; //GeV
      momy = mcHit->getMomentumY()/1000.;
      momz = mcHit->getMomentumZ()/1000.;
    }else{
      PID = -999;
      m_chargeParticle_t = -999;
      posx = -999.;
      posy = -999.;
      posz = -999.;
      momx = -999.;
      momy = -999.;
      momz = -999.;
    }

    //match mdcDigi with mcParticle
    double initial_posx = -999;
    double initial_posy = -999;
    double initial_posz = -999;
    double initial_momx = -999;
    double initial_momy = -999;
    double initial_momz = -999;
    if (mcParticleMap.find(trkIndex) != mcParticleMap.end()) {
      const auto& mcParticleData = mcParticleMap[trkIndex];
      initial_posx = mcParticleData[0] ; 
      initial_posy = mcParticleData[1] ;
      initial_posz = mcParticleData[2] ;
      initial_momx = mcParticleData[3] ; 
      initial_momy = mcParticleData[4] ;
      initial_momz = mcParticleData[5] ;
    } else {
      initial_posx = -999.;
      initial_posy = -999.;
      initial_posz = -999.;
      initial_momx = -999.;
      initial_momy = -999.;
      initial_momz = -999.;
    }

    m_csvFile
      <<run<<","
      <<evt<<","
      <<trkIndex<<","
      <<PID<<","
      <<isSignal<<","
      <<gid<<","
      <<wire<<","
      <<loclayer<<","
      <<glblayer<<","
      <<sprlayer<<","
      <<rawDriftDist<<","
      <<rawDriftDistErr<<","
      <<middle_x<<","
      <<middle_y<<","
      <<middle_z<<","
      <<posx<<","
      <<posy<<","
      <<posz<<","
      <<momx<<","
      <<momy<<","
      <<momz<<","
      <<initial_momx<<","
      <<initial_momy<<","
      <<initial_momz<<","
      <<initial_posx<<","
      <<initial_posy<<","
      <<initial_posz<<","
      <<endl;
  }

  return true;
}//dumpCvsFile


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * *
StatusCode MdcDumpAlg::finalize() {
  MsgStream log(msgSvc(), name());
  log<<MSG::INFO<<"in finalize()"<<endmsg;

  ///close csv files
  if(m_csvFile.is_open()) m_csvFile.close();

  return StatusCode::SUCCESS;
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
  }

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

  return;
}


