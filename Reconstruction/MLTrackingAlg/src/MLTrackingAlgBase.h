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

    // Structures to hold the hit
    struct Hit
    {
        int recTrackId;
        int gid;
        double driftDist;
        double driftDistErr;
        double centerX;
        double centerY;
        double centerZ;
        double momX;
        double momY;
        double momZ;
        double posX;
        double posY;
        double posZ;
        int charge;
        double beta;
    };

    typedef std::vector<Hit> Hits; // vector of hits

    // Structures to hold the track
    struct Track
    {
        int recTrackId;
        int nHits;
        double centerX;
        double centerY;
        double centerZ;
        double momX;
        double momY;
        double momZ;
        double posX;
        double posY;
        double posZ;
        int charge;
        Hits hits;
    };
    typedef std::vector<Track> Tracks; // vector of tracks

protected:
    IMdcGeomSvc *mdcGeomSvc;
    IRawDataProviderSvc *rawDataProviderSvc;
    IMdcCalibFunSvc *mdcCalibFunSvc;
    Event::EventHeader *eventHeader;
    int debug{0};
    bool isMdcGeomSvcNotInit{true}; // Flag to check if MdcGeomSvc is initialized
    RecMdcHitCol *recMdcHitCol;
    RecMdcTrackCol *recMdcTrackCol;
    std::map<int, MdcDigi*> mdcDigiMap; // Map to hold MdcDigi objects by their gid

    void storeTrack(const Track track);
    void storeHits(int currentTrackId, const Hits& hits, HitRefVec &hitRefVec);
    void convertToRecMdcTrack(const Track &track, RecMdcTrack &recMdcTrack);
    void convertToRecMdcHit(const Hit &hit, RecMdcHit &recMdcHit);
    void printRecMdcTrackCol();

private:
    void createDigiMap();
    StatusCode initializeMdcGeomSvc();
    StatusCode prepareTDS();
};
