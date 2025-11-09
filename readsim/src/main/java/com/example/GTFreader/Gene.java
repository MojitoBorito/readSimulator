package com.example.GTFreader;

import java.util.HashMap;
import java.util.HashSet;
import java.util.Objects;

public class Gene {
    String geneID;
    String geneName;
    int start;
    int end;
    char strand;
    String chr;
    HashMap<String, Transcript> transcripts;
    HashSet<String> numCDS;

    public Gene(String geneID, String geneName, String chr, char strand){
        this.geneID = geneID;
        this.transcripts = new HashMap<>();
        this.geneName = geneName;
        this.chr = chr;
        this.strand = strand;
    }
    public Transcript addTranscript(String transcriptID){
        return this.transcripts.computeIfAbsent(transcriptID, k -> new Transcript(k, chr, strand));
    }

    //-----------------setters-----------------//

    public void setGeneID(String geneID) {
        this.geneID = geneID;
    }

    public void setChr(String chr) {
        this.chr = chr;
    }

    public void setGeneName(String geneName) {
        this.geneName = geneName;
    }

    public void setEnd(int end) {
        this.end = end;
    }

    public void setStart(int start) {
        this.start = start;
    }

    public void setStrand(char strand) {
        this.strand = strand;
    }

    public int getAnnotatedCDS(){
        return this.numCDS.size();
    }

    public int getAnnotatedTranscripts(){
        return this.transcripts.size();
    }

    public HashMap<String, Transcript> getTranscripts() {
        return transcripts;
    }

    @Override
    public boolean equals(Object obj) {
        if (obj instanceof Gene){
            return this.geneID.equals(((Gene)obj).geneID);
        }
        return false;
    }

    @Override
    public int hashCode() {
        return Objects.hash(geneID, start, end, chr, strand);
    }

    @Override
    public String toString() {
        return "gene_id: " + this.geneID + "\t" +
                "gene_name: " + this.geneName + "\t"+
                "num_trans: "+ this.transcripts.size();
    }
}
