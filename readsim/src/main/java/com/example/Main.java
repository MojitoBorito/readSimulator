package com.example;

import com.example.GTFreader.Exon;
import com.example.GTFreader.Gene;
import com.example.GTFreader.Genome;
import com.example.GTFreader.Transcript;

import java.io.BufferedReader;
import java.io.IOException;
import java.io.PrintWriter;
import java.nio.file.Files;
import java.nio.file.Paths;
import java.util.ArrayList;
import java.util.List;

public class Main {
    /*static void main() throws IOException {
        Genome gtf = new Genome("/home/mojito/Desktop/Projects/Data/Homo_sapiens.GRCh38.90.gtf");
        gtf.parseGTF();
        System.out.println(gtf.getGenes().size());
        int trans = 0;
        int exon = 0;
        for (Gene gene: gtf.getGenes().values()){
            trans += gene.getAnnotatedTranscripts();
            for (Transcript transcript : gene.getTranscripts().values()){
                exon += transcript.getExonVec().size();
            }
        }
        System.out.println(trans);
        System.out.println(exon);
    }*/


    public static void main(String[] args) throws IOException {
        Genome gtf = new Genome("/home/mojito/Desktop/Projects/Data/Homo_sapiens.GRCh37.75.gtf");
        gtf.readGTF();
        ReadCounts counts = new ReadCounts("/home/mojito/Desktop/Projects/Data/simul.readcons", gtf);
        counts.readCounts();
        ReadFastaSeq fastaSeq = new ReadFastaSeq("/home/mojito/Desktop/Projects/Data/Homo_sapiens.GRCh37.75.dna.toplevel.fa.fai",
                "/home/mojito/Desktop/Projects/Data/Homo_sapiens.GRCh37.75.dna.toplevel.fa");
        /*ArrayList<Transcript> list = new ArrayList<>();
        for (Gene g: gtf.getGenes().values()){
            list.addAll(g.getTranscripts().values());
        }*/
        fastaSeq.getSequences(counts.getTranscripts());
        for (Transcript t: counts.getTranscripts()) {
            System.out.println(t);
        }
    }
}

