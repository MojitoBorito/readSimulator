package com.example;

import com.example.GTFreader.Genome;
import com.example.GTFreader.Transcript;

import java.io.IOException;


public class Main {

    public static void main(String[] args) throws IOException {
        long start = System.nanoTime();

        CmdParser cmdParser = new CmdParser("-length", "-frlength", "-SD",
                "-readcounts", "-mutationrate", "-fasta", "-fidx", "-gtf", "-od");
        cmdParser.setMandatory("-length", "-frlength", "-SD",
                "-readcounts", "-mutationrate", "-fasta", "-fidx", "-gtf", "-od");
        cmdParser.setFile("-readcounts", "-fasta", "-fidx", "-gtf", "-od");
        cmdParser.setDouble("-mutationrate");
        cmdParser.setInt("-length", "-frlength", "-SD");
        cmdParser.parse(args);
        int readLength = cmdParser.getInt("-length");
        int frlength = cmdParser.getInt("-frlength");
        int sd = cmdParser.getInt("-SD");
        double mutRate = cmdParser.getDouble("-mutationrate");
        String readCounts = cmdParser.getValue("-readcounts");
        String gtfFile = cmdParser.getValue("-gtf");
        String odFile = cmdParser.getValue("-od");
        String fastaFile = cmdParser.getValue("-fasta");
        String fastaIndexFile = cmdParser.getValue("-fidx");

        Genome gtf = new Genome(gtfFile);
        gtf.readGTF();
        ReadCounts counts = new ReadCounts(readCounts, gtf);
        counts.readCounts();
        long end = System.nanoTime();
        //System.out.print((end - start) / 1_000_000_000.0 + "\t");
        ReadFastaSeq fastaSeq = new ReadFastaSeq(fastaIndexFile, fastaFile);
        fastaSeq.getSequences(counts.getTranscripts());
        ReadSimulator simulator = new ReadSimulator(counts, frlength, sd, readLength, (int)(mutRate*100), odFile);
        simulator.simulate();
        long last = System.nanoTime();
        //System.out.println((last - start) / 1_000_000_000.0 + "\t");
    }

}

