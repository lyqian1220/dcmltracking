#pragma once

#include "MLTrackingAlgBase.h"
///
/// MLTrackReader is an algorithm to read ML tracks and hits from CSV files.
///
/// It reads the tracks and hits from specified inference CSV files, stores them into RecMdcTrackCol and RecMdcHitCol collections,
/// and provides access to these collections.
///


class MLTrackReader : public MLTrackingAlgBase
{
public:
    MLTrackReader(const std::string &name, ISvcLocator *pSvcLocator);
    StatusCode initialize();
    StatusCode execute();
    StatusCode finalize();

private:
    std::string mlTrackFile;
    std::string mlHitsFile;
    int evtMax;
    int iEvent{0};

    std::map<long, Tracks> trackMap;                           // eventId, map of recTrackId and track, <eventId, vector of Track>
    std::map<long, Tracks>::iterator trackMapIter;             // iterator for track map
    std::map<long, std::map<int, Hits>> hitsMap;               // eventId, map of recTrackId and hits
    std::map<long, std::map<int, Hits>>::iterator hitsMapIter; // iterator for hits map, <eventId, <trackId,Hits>>

    void readHitsFromCSV(const std::string filename);   // read hits from csv file
    void readTracksFromCSV(const std::string filename); // read tracks from csv file

    void storeTrack();
    void storeHits(int trackId, HitRefVec &hitRefVec);
};