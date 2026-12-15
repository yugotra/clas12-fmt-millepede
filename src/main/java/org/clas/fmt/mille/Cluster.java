package org.clas.fmt.mille;

/** An FMT cluster as stored in FMT::Clusters (centroid = local y in cm). */
public class Cluster {
    public int index, layer, size, seedStrip, trackIndex;
    public double centroid, centroidError, energy, time;
    public int region;   // 1..4, from the seed strip
}
