package com.example.GTFparser;

import java.util.ArrayList;
import java.util.Comparator;
import java.util.Objects;

public class Transcript {
    String geneID;
    String transcriptID;
    int start;
    int end;
    char strand;
    String chr;
    ArrayList<CDS> cdsVec;
    ArrayList<Intron> intronVec;
    boolean inverse = false;


    public Transcript(String geneID, String transcriptID, String chr, char strand ){
        this.geneID = geneID;
        this.transcriptID = transcriptID;
        this.chr = chr;
        this.strand = strand;
        cdsVec = new ArrayList<>();
        intronVec = new ArrayList<>();
    }


    public void appendCDS(CDS cds){
        this.cdsVec.add(cds);
    }

    public void arrangeCDS(){
        cdsVec.sort(Comparator.comparingInt(x -> x.start));
    }

    public void computeIntrons(){
        if (inverse) return;
        arrangeCDS();
        int start = 0;
        int end = 0;
        CDS cds;
        for (int i = 0; i<cdsVec.size()-1; i++){
            cds = cdsVec.get(i);
            start = cdsVec.get(i).end+1;
            end = cdsVec.get(i+1).start-1;
            intronVec.add(new Intron(cds.geneID, cds.transcriptID, start, end, cds.chr, cds.strand));
        }
        inverse = true;
    }

    //-----------------setters-----------------//


    public void setStart(int start) {
        this.start = start;
    }

    public void setEnd(int end) {
        this.end = end;
    }

    public void setStrand(char strand) {
        this.strand = strand;
    }
    public void setChr(String chr) {
        this.chr = chr;
    }

    @Override
    public boolean equals(Object obj) {
        if (obj instanceof Transcript) {
            return this.transcriptID.equals(((Transcript) obj).transcriptID);
        }
        return false;
    }

    @Override
    public int hashCode() {
        return Objects.hash(transcriptID);
    }

    @Override
    public String toString() {
        return "transcript_id: " + this.transcriptID + "\t"+ "gene_id: " + this.geneID + "\t"+ "cds_num: "+  this.cdsVec.size();
    }
}
