package com.example.GTFreader;

import java.util.ArrayList;
import java.util.Comparator;
import java.util.Objects;

public class Transcript {
    String transcriptID;
    String GeneID;
    int start;
    int end;
    char strand;
    String chr;
    ArrayList<Exon> exonVec;
    //ArrayList<Intron> intronVec;
    boolean sorted = false;
    byte[] sequence;

    public static final Comparator<Transcript> chrExonComparator =
            Comparator.comparing((Transcript t) -> t.chr)
                    .thenComparingInt(Transcript::getFirstExonStart);

    public Transcript(String GeneID, String transcriptID, String chr, char strand ){
        this.GeneID = GeneID;
        this.transcriptID = transcriptID;
        this.chr = chr;
        this.strand = strand;
        exonVec = new ArrayList<>();
        //intronVec = new ArrayList<>();
    }


    public void appendExon(Exon exon){
        this.exonVec.add(exon);
    }

    public void arrangeExon(){
        if(sorted){
            return;
        }
        exonVec.sort(Comparator.comparingInt(x -> x.start));
        sorted = true;
    }

    /*
    public void computeIntrons(){
        if (inverse) return;
        arrangeExon();
        int start = 0;
        int end = 0;
        Exon cds;
        for (int i = 0; i< exonVec.size()-1; i++){
            cds = exonVec.get(i);
            start = exonVec.get(i).end+1;
            end = exonVec.get(i+1).start-1;
            intronVec.add(new Intron(start, end, cds.chr, cds.strand));
        }
        inverse = true;
    }*/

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

    public ArrayList<Exon> getExonVec() {
        return exonVec;
    }

    public byte[] getSequence() {
        return sequence;
    }
    public void setSequence(byte[] sequence) {
        this.sequence = sequence;
    }

    public int getFirstExonStart() {
        return exonVec.isEmpty() ? Integer.MAX_VALUE : exonVec.getFirst().start;
    }

    public String getChr() {
        return chr;
    }

    public char getStrand() {
        return strand;
    }

    public String getTranscriptID() {
        return transcriptID;
    }

    public String getGeneID() {
        return GeneID;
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
        return transcriptID + ": " + sequence;
    }
}
