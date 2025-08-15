#ifndef MLTrackReader_h
#define MLTrackReader_h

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
    std::string m_MLTrackFile;
    std::string m_MLHitsFile;
    int m_evtMax;
    int m_iEvent{0};

    std::map<std::pair<int, int>, Tracks> trackMap; // <run,eventId>, map of recTrackId and track, <<run,eventId>, vector of Track>
    std::map<std::pair<int, int>, Tracks>::iterator trackMapIter; // iterator for track map

    std::map<std::pair<int, int>, std::map<int, Hits>> hitsMap; // <run,eventId>, map of recTrackId and hits
    std::map<std::pair<int, int>, std::map<int, Hits>>::iterator hitsMapIter; //iterator for hits map

    void readHitsFromCSV(const std::string filename);   // read hits from csv file
    void readTracksFromCSV(const std::string filename); // read tracks from csv file

    void storeTrack();
    void storeHits(int trackId, HitRefVec &hitRefVec);
};
#endif
