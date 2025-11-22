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
    int mutRate;
    String outputDir;
    Random rand;
    long startSim;
    long endSim;
    double totalSim;
    long startWrite;
    long endWrite;
    double totalWrite;

    public ReadSimulator(ReadCounts readCounts, int mean, int sd, int readLength, int mutRate,  String outputDir) {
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
        boolean fwFound;
        boolean rwFound;
        StringBuilder fwMut =  new StringBuilder();
        StringBuilder rwMut =  new StringBuilder();
        StringBuilder fwRegion = new StringBuilder();
        StringBuilder rwRegion = new StringBuilder();
        StringBuilder readInfo = new StringBuilder();
        StringBuilder fwReads = new StringBuilder();
        StringBuilder rwReads = new StringBuilder();
        int fwExonsVisited;
        int rwExonsVisited;
        int exonLength;
        int temp1;
        int temp2;
        int flushThresh = 1_000_000;
        String qualityString = "I".repeat(readLength);
        try(BufferedWriter fwFastq = new BufferedWriter(new FileWriter(outputDir+"/fw.fastq"), 262144);
            BufferedWriter rwFastq = new BufferedWriter(new FileWriter(outputDir+"/rw.fastq"), 262144);
            BufferedWriter mapInfo = new BufferedWriter(new FileWriter(outputDir+"/read.mappinginfo"), 262144))
        {
            mapInfo.write("readid\tchr\tgene\ttranscript\tt_fw_regvec\tt_rw_regvec\tfw_regvec\trw_regvec\tfw_mut\trw_mut\n");
            for (Transcript transcript : readCounts.transcripts) {
                for (int i = 0; i < readCounts.transCounts.get(transcript.getTranscriptID()); i++){
                    startSim = System.nanoTime();
                    sequence = transcript.getSequence();
                    do {
                        frLength = (int) Math.round(nd.sample());
                    } while (frLength < readLength || frLength >= sequence.length);
                    fwStart = rand.nextInt(sequence.length - frLength);
                    fwEnd = fwStart + readLength;
                    rwStart = fwStart + frLength - readLength;
                    rwEnd = fwStart + frLength;

                    readInfo.append(id).append('\t');
                    readInfo.append(transcript.getChr()).append('\t');
                    readInfo.append(transcript.getGeneID()).append('\t');
                    readInfo.append(transcript.getTranscriptID()).append('\t');
                    if (transcript.getStrand() == '+'){
                        fwRead = BaseManipulation.getFwRead(sequence, fwStart, fwEnd, readLength, rand, mutRate, fwMut);
                        rwRead = BaseManipulation.getRwRead(sequence, rwStart, rwEnd, readLength, rand, mutRate, rwMut);
                        readInfo.append(fwStart).append('-').append(fwEnd).append('\t');
                        readInfo.append(rwStart).append('-').append(rwEnd).append('\t');
                    }
                    else {
                        rwRead = BaseManipulation.getFwRead(sequence, fwStart, fwEnd, readLength, rand, mutRate, rwMut);
                        fwRead = BaseManipulation.getRwRead(sequence, rwStart, rwEnd, readLength, rand, mutRate, fwMut);
                        readInfo.append(sequence.length-rwEnd).append('-').append(sequence.length-rwStart).append('\t');
                        readInfo.append(sequence.length-fwEnd).append('-').append(sequence.length-fwStart).append('\t');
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
                        if (!fwFound && fwStart >= fwExonsVisited && fwStart < fwExonsVisited + exonLength && fwLength > 0){  //finding the start of the read for fw
                            fwFound = true;
                            fwRegion.append(exon.getStart() + fwStart - fwExonsVisited);
                            fwRegion.append('-');
                            if (fwStart + fwLength < fwExonsVisited + exonLength){
                                fwRegion.append(exon.getStart() + fwStart - fwExonsVisited + fwLength);
                                fwLength = 0;
                                fwFound = false;
                            } else {
                                fwRegion.append(exon.getEnd()+1);
                                fwLength -= exonLength - (fwStart - fwExonsVisited);
                            }
                        } else if (fwFound && fwLength > 0) { //first start of read found for fw
                            fwRegion.append("|");
                            fwRegion.append(exon.getStart());
                            fwRegion.append('-');
                            if (exon.getEnd() >= exon.getStart() + fwLength){
                                fwRegion.append(exon.getStart() + fwLength);
                                fwLength = 0;
                            } else {
                                fwRegion.append(exon.getEnd()+1);
                                fwLength -= exonLength;
                            }
                        } //Reverse read here
                        if (!rwFound && rwStart >= rwExonsVisited && rwStart < rwExonsVisited + exonLength && rwLength > 0){ //finding start of read
                            rwFound = true;
                            rwRegion.append(exon.getStart() + rwStart - rwExonsVisited);
                            rwRegion.append('-');
                            if (rwStart + rwLength < rwExonsVisited + exonLength){
                                rwRegion.append(exon.getStart() + rwStart - rwExonsVisited + rwLength);
                                rwLength = 0;
                                rwFound = false;
                            } else {
                                rwRegion.append(exon.getEnd()+1);
                                rwLength -= exonLength - (rwStart - rwExonsVisited);
                            }
                        } else if (rwFound && rwLength > 0) { //start found looping further.
                            rwRegion.append("|");
                            rwRegion.append(exon.getStart());
                            rwRegion.append('-');
                            if (exon.getEnd() >= exon.getStart() + rwLength){
                                rwRegion.append(exon.getStart() + rwLength);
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
                    endSim = System.nanoTime();
                    totalSim += (endSim - startSim) / 1_000_000_000.0;

                    startWrite =  System.nanoTime();
                    readInfo.append(fwRegion).append('\t');
                    readInfo.append(rwRegion).append('\t');
                    readInfo.append(fwMut).append('\t');
                    readInfo.append(rwMut).append('\n');

                    fwReads.append('@').append(id).append('\n');
                    fwReads.append(fwRead).append('\n');
                    fwReads.append('+').append(id).append('\n');
                    fwReads.append(qualityString).append('\n');

                    rwReads.append('@').append(id).append('\n');
                    rwReads.append(rwRead).append('\n');
                    rwReads.append('+').append(id).append('\n');
                    rwReads.append(qualityString).append('\n');

                    if (readInfo.length() > flushThresh) {
                        mapInfo.write(readInfo.toString());
                        readInfo.setLength(0);
                    }
                    if (fwReads.length() > flushThresh) {
                        fwFastq.write(fwReads.toString());
                        fwReads.setLength(0);
                    }
                    if (rwReads.length() > flushThresh) {
                        rwFastq.write(rwReads.toString());
                        rwReads.setLength(0);
                    }
                    endWrite = System.nanoTime();
                    totalWrite += (endWrite - startWrite) / 1_000_000_000.0;
                    fwMut.setLength(0);
                    rwMut.setLength(0);
                    fwRegion.setLength(0);
                    rwRegion.setLength(0);
                    id++;
                }
            }
            startWrite =  System.nanoTime();
            mapInfo.write(readInfo.toString());
            fwFastq.write(fwReads.toString());
            rwFastq.write(rwReads.toString());
            endWrite = System.nanoTime();
            totalWrite += (endWrite - startWrite) / 1_000_000_000.0;
        } catch (IOException e) {
            e.printStackTrace();
            throw new RuntimeException(e);
        }
        System.out.print(totalSim+"\t");
        System.out.print(totalWrite+"\t");
    }

}
