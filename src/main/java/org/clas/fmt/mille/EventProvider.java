package org.clas.fmt.mille;

import java.util.List;

/** Source of events: real HIPO files or the toy simulation. */
public interface EventProvider extends AutoCloseable {
    /** Advance to the next event; false at the end. */
    boolean next() throws Exception;
    int run();
    /** event number within the run, 0 if unknown; used to select a time slice of a run */
    default long eventNumber() { return 0; }
    double torus();
    double solenoid();
    List<Track> tracks();
    /** clusters[layer-1] */
    List<Cluster>[] clusters();
    long eventsRead();
    @Override
    default void close() throws Exception {}
}
