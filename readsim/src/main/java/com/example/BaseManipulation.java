package com.example;

import java.util.Random;

public class BaseManipulation {
    private static final byte[] COMPLEMENT_TABLE = new byte[128];
    public static final char[] BASES = {'A', 'C', 'G', 'T'};
    static {
        for (int i = 0; i < 128; i++) {
            COMPLEMENT_TABLE[i] = (byte) i;
        }
        COMPLEMENT_TABLE['A'] = 'T';
        COMPLEMENT_TABLE['T'] = 'A';
        COMPLEMENT_TABLE['G'] = 'C';
        COMPLEMENT_TABLE['C'] = 'G';
        COMPLEMENT_TABLE['a'] = 't';
        COMPLEMENT_TABLE['t'] = 'a';
        COMPLEMENT_TABLE['g'] = 'c';
        COMPLEMENT_TABLE['c'] = 'g';
    }

    public static byte complement_Lookup(byte base) {
        return COMPLEMENT_TABLE[base & 0xFF];
    }

    public static char randomBaseExcept(byte base, Random rand) {
        char c = (char) base;
        return switch (c) {
            case 'A' -> {
                int r = rand.nextInt(3);
                yield (r == 0) ? 'C' : (r == 1) ? 'G' : 'T';
            }
            case 'C' -> {
                int r = rand.nextInt(3);
                yield (r == 0) ? 'A' : (r == 1) ? 'G' : 'T';
            }
            case 'G' -> {
                int r = rand.nextInt(3);
                yield (r == 0) ? 'A' : (r == 1) ? 'C' : 'T';
            }
            case 'T' -> {
                int r = rand.nextInt(3);
                yield (r == 0) ? 'A' : (r == 1) ? 'C' : 'G';
            }
            default -> BASES[rand.nextInt(4)];
        };
    }

    public static char[] getRwRead(byte[] seq, int start, int end, int readLength, Random rand, double mutRate, StringBuilder builder) {
        char[] read = new char[readLength];
        int c = 0;
        for (int i = end-1; i >= start; i--) {
            read[c] = mutate(complement_Lookup(seq[i]), rand, mutRate, builder, c);
            c++;
        }
        return read;
    }
    public static char[] getFwRead(byte[] seq, int start, int end, int readLength, Random rand, double mutRate, StringBuilder builder) {
        char[] read = new char[readLength];
        int c = 0;
        for (int i = start; i < end; i++){
            read[c] = mutate(seq[i], rand, mutRate, builder, c);
            c++;
        }
        return read;
    }

    public static char mutate(byte base, Random rand, double mutRate, StringBuilder builder, int index) {
        if (rand.nextInt(10000) < (int)(mutRate*100)){
            if (!builder.isEmpty()) builder.append(",");
            builder.append(index);
            return randomBaseExcept(base, rand);
        }else {
            return  (char) base;
        }
    }
}
