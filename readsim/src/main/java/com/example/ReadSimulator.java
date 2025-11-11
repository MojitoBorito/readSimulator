package com.example;


import com.example.GTFreader.Exon;
import com.example.GTFreader.Transcript;
import org.apache.commons.math3.distribution.NormalDistribution;

import java.io.BufferedWriter;
import java.io.FileWriter;
import java.io.IOException;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.Random;


public class ReadSimulator {
    ReadCounts readCounts;
    NormalDistribution nd;
    int readLength;
    double mutRate;
    String outputDir;
    Random rand;

    public ReadSimulator(ReadCounts readCounts, int mean, int sd, int readLength, double mutRate,  String outputDir) {
        this.readCounts = readCounts;
        this.mutRate = mutRate;
        this.readLength = readLength;
        this.nd = new NormalDistribution(mean, sd);
        this.outputDir = outputDir;
        rand = new Random();
    }

    public void simulate() {
        int id = 0;
        int frLength;
        byte[] sequence;
        char[] fwRead;
        char[] rwRead;
        int fwStart;
        int fwEnd;
        int rwStart;
        int rwEnd;
        int fwLength;
        int rwLength;
        int tranStart;
        int localStart;
        boolean fwFound;
        boolean rwFound;
        StringBuilder fwMut =  new StringBuilder();
        StringBuilder rwMut =  new StringBuilder();
        StringBuilder fwRegion = new StringBuilder();
        StringBuilder rwRegion = new StringBuilder();
        StringBuilder line = new StringBuilder();
        int fwExonsVisited;
        int rwExonsVisited;
        int exonLength;
        int temp1;
        int temp2;
        try(BufferedWriter fwFastq = new BufferedWriter(new FileWriter(outputDir+"/fw.fastq"));
            BufferedWriter rwFastq = new BufferedWriter(new FileWriter(outputDir+"/rw.fastq"));
            BufferedWriter mapInfo = new BufferedWriter(new FileWriter(outputDir+"/read.mappinginfo")))
        {
            mapInfo.write("readid\tchr\tgene\ttranscript\tt_fw_regvec\tt_rw_regvec\tfw_regvec\trw_regvec\tfw_mut\trw_mut\n");
            for (Transcript transcript : readCounts.transcripts) {
                for (int i = 0; i < readCounts.transCounts.get(transcript.getTranscriptID()); i++){
                    sequence = transcript.getSequence();
                    do {
                        frLength = (int) Math.round(nd.sample());
                    } while (frLength < readLength || frLength > sequence.length);
                    fwStart = rand.nextInt(sequence.length - frLength);
                    fwEnd = fwStart + readLength;
                    rwStart = fwStart + frLength - readLength;
                    rwEnd = fwStart + frLength;

                    line.append(id).append('\t');
                    line.append(transcript.getChr()).append('\t');
                    line.append(transcript.getGeneID()).append('\t');
                    line.append(transcript.getTranscriptID()).append('\t');
                    if (transcript.getStrand() == '+'){
                        fwRead = BaseManipulation.getFwRead(sequence, fwStart, fwEnd, readLength, rand, mutRate, fwMut);
                        rwRead = BaseManipulation.getRwRead(sequence, rwStart, rwEnd, readLength, rand, mutRate, rwMut);
                        line.append(fwStart).append('-').append(fwEnd).append('\t');
                        line.append(rwStart).append('-').append(rwEnd).append('\t');
                    }
                    else {
                        rwRead = BaseManipulation.getFwRead(sequence, fwStart, fwEnd, readLength, rand, mutRate, rwMut);
                        fwRead = BaseManipulation.getRwRead(sequence, rwStart, rwEnd, readLength, rand, mutRate, fwMut);
                        line.append(sequence.length-rwStart).append('-').append(sequence.length-rwEnd).append('\t');
                        line.append(sequence.length-fwStart).append('-').append(sequence.length-fwEnd).append('\t');
                        temp1 = rwStart;
                        temp2 =  rwEnd;
                        rwStart = fwStart;
                        rwEnd = fwEnd;
                        fwStart = temp1;
                        fwEnd = temp2;
                    }
                    fwLength = readLength;
                    rwLength = readLength;
                    fwFound = false;
                    rwFound = false;
                    fwExonsVisited = 0;
                    rwExonsVisited = 0;
                    for (Exon exon: transcript.getExonVec()){
                        exonLength = exon.getEnd()-exon.getStart()+1;
                        if (!fwFound && fwStart >= fwExonsVisited && fwStart < fwExonsVisited + exonLength && fwLength > 0){
                            fwFound = true;
                            fwRegion.append(exon.getStart() + fwStart + 1 - fwExonsVisited);
                            fwRegion.append('-');
                            if (fwStart + fwLength < fwExonsVisited + exonLength){
                                fwRegion.append(exon.getStart() + fwStart + 1 - fwExonsVisited + readLength);
                                fwLength = 0;
                                fwFound = false;
                            } else {
                                fwRegion.append(exon.getEnd()+1);
                                fwLength -= exonLength;
                            }
                        } else if (fwFound && fwLength > 0) {
                            fwRegion.append("|");
                            fwRegion.append(exon.getStart());
                            fwRegion.append('-');
                            if (fwStart + fwLength < fwExonsVisited + exonLength){
                                fwRegion.append(exon.getStart() + fwStart + 1 - fwExonsVisited + readLength);
                                fwLength = 0;
                                fwFound = false;
                            } else {
                                fwRegion.append(exon.getEnd()+1);
                                fwLength -= exonLength;
                            }
                        }
                        if (!rwFound && rwStart >= rwExonsVisited && rwStart < rwExonsVisited + exonLength && rwLength > 0){
                            rwFound = true;
                            rwRegion.append(exon.getStart() + rwStart + 1 - rwExonsVisited);
                            rwRegion.append('-');
                            if (rwStart + rwLength < rwExonsVisited + exonLength){
                                rwRegion.append(exon.getStart() + rwStart + 1 - rwExonsVisited + readLength);
                                rwLength = 0;
                                rwFound = false;
                            } else {
                                rwRegion.append(exon.getEnd()+1);
                                rwLength -= exonLength;
                            }
                        } else if (rwFound && rwLength > 0) {
                            rwRegion.append("|");
                            rwRegion.append(exon.getStart());
                            rwRegion.append('-');
                            if (rwStart + rwLength < rwExonsVisited + exonLength){
                                rwRegion.append(exon.getStart() + rwStart + 1 - rwExonsVisited + readLength);
                                rwLength = 0;
                                rwFound = false;
                            } else {
                                rwRegion.append(exon.getEnd()+1);
                                rwLength -= exonLength;
                            }
                        }
                        fwExonsVisited += exonLength;
                        rwExonsVisited += exonLength;
                    }
                    if (fwRegion.isEmpty()){
                        System.out.println("here");
                    }
                    if (rwRegion.isEmpty()){
                        System.out.println("here");
                    }
                    line.append(fwRegion).append('\t');
                    line.append(rwRegion).append('\t');
                    line.append(fwMut).append('\t');
                    line.append(rwMut).append('\n');
                    mapInfo.write(line.toString());

                    line.setLength(0);
                    line.append('@').append(id).append('\n');
                    line.append(fwRead).append('\n');
                    line.append('+').append(id).append('\n');
                    line.append("I".repeat(readLength)).append('\n');
                    fwFastq.write(line.toString());

                    line.setLength(0);
                    line.append('@').append(id).append('\n');
                    line.append(rwRead).append('\n');
                    line.append('+').append(id).append('\n');
                    line.append("I".repeat(readLength)).append('\n');
                    rwFastq.write(line.toString());

                    line.setLength(0);
                    fwMut.setLength(0);
                    rwMut.setLength(0);
                    fwRegion.setLength(0);
                    rwRegion.setLength(0);
                    id++;
                }
            }
        } catch (IOException e) {
            e.printStackTrace();
            throw new RuntimeException(e);
        }
    }


}
