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
        Genome gtf = new Genome("/home/mojito/Desktop/Projects/Gobi/readsimulator/readsim/simple.gtf");
        gtf.parseGTF();
        ReadFastaSeq fastaSeq = new ReadFastaSeq("/home/mojito/Desktop/Projects/Gobi/readsimulator/readsim/simple.fa.fai",
                "/home/mojito/Desktop/Projects/Gobi/readsimulator/readsim/simple.fa");
        ArrayList<Transcript> list = new ArrayList<>();
        for (Gene g: gtf.getGenes().values()){
            list.addAll(g.getTranscripts().values());
        }
        fastaSeq.getSequences(list);
        for (Transcript t: list){
            System.out.println(t);
        }
    }
}

