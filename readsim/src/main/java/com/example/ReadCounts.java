package com.example;

import com.example.GTFreader.Gene;
import com.example.GTFreader.Genome;
import com.example.GTFreader.Transcript;

import java.io.BufferedReader;
import java.io.FileReader;
import java.io.IOException;
import java.util.ArrayList;
import java.util.HashMap;

public class ReadCounts {
    String transFile;
    Genome genome;
    HashMap<String, Integer> transCounts;
    ArrayList<Transcript> transcripts;

    public ReadCounts(String transFile, Genome genome){
        this.transFile = transFile;
        this.genome = genome;
        transCounts = new HashMap<>();
        transcripts = new ArrayList<>();
    }

    public void readCounts() throws IOException {
        BufferedReader reader = new BufferedReader(new FileReader(transFile));
        String line;
        String[] fields;
        String geneID;
        String transcriptID;
        int counts;
        boolean first = true;
        while((line = reader.readLine()) != null){
            if (first){
                first = false;
                continue;
            }
            fields = line.split("\t", 3);
            if (fields.length < 3){
                continue;
            }
            geneID = fields[0];
            transcriptID = fields[1];
            counts = Integer.parseInt(fields[2]);
            transCounts.put(transcriptID, counts);
            Gene gene = genome.getGenes().get(geneID);
            Transcript transcript = gene.getTranscripts().get(transcriptID);
            transcripts.add(transcript);
            transcript.arrangeExon();
        }
        reader.close();
    }

    public ArrayList<Transcript> getTranscripts() {
        return transcripts;
    }
}
