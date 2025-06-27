#pragma once

#include "EventModel/EventHeader.h"
#include "GaudiKernel/Algorithm.h"
#include "GaudiKernel/SmartDataPtr.h"
#include "MdcRecEvent/RecMdcHit.h"
#include "MdcRecEvent/RecMdcTrack.h"

#include <map>
#include <vector>

class IMdcGeomSvc;
class IRawDataProviderSvc;
class IMdcCalibFunSvc;
class MdcDigi;

class MLTrackingAlgBase : public Algorithm
{
public:
    MLTrackingAlgBase(const std::string &name, ISvcLocator *pSvcLocator);
    virtual ~MLTrackingAlgBase() {}

    StatusCode initialize();
    StatusCode execute();
    StatusCode finalize();

    // Structures to hold the track
    struct Track
    {
        int recTrackId;
        int nHits;
        double momX;
        double momY;
        double momZ;
        double posX;
        double posY;
        double posZ;
        int charge;
    };
    typedef std::vector<Track> Tracks; // vector of tracks

    // Structures to hold the hit
    struct Hit
    {
        int recTrackId;
        int gid;
        double driftDist;
        double driftDistErr;
        double TDC;
        double posZ;
    };

    typedef std::vector<Hit> Hits; // vector of hits

protected:
    IMdcGeomSvc *mdcGeomSvc;
    IRawDataProviderSvc *rawDataProviderSvc;
    IMdcCalibFunSvc *mdcCalibFunSvc;
    Event::EventHeader *eventHeader;
    int debug{false};
    bool isMdcGeomSvcNotInit{true}; // Flag to check if MdcGeomSvc is initialized
    RecMdcHitCol *recMdcHitCol;
    RecMdcTrackCol *recMdcTrackCol;
    std::map<int, MdcDigi*> mdcDigiMap; // Map to hold MdcDigi objects by their gid

    void convertToRecMdcTrack(const Track &track, RecMdcTrack &recMdcTrack);
    void convertToRecMdcHit(const Hit &hit, RecMdcHit &recMdcHit);

private:
    void createDigiMap();
    StatusCode initializeMdcGeomSvc();
    StatusCode prepareTDS();

};
