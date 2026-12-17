package org.jlab.ahdc.followup;

import java.io.BufferedWriter;
import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.StandardOpenOption;

/** Small CSV output utility; numerical work remains in the pinned native code. */
public final class CsvTable implements AutoCloseable {
    private final BufferedWriter out;
    private final int columns;
    private long rows;
    public CsvTable(Path path, String... names) throws IOException {
        Files.createDirectories(path.toAbsolutePath().getParent());
        out=Files.newBufferedWriter(path, StandardCharsets.UTF_8, StandardOpenOption.CREATE_NEW);
        columns=names.length; write((Object[])names);
    }
    private void write(Object... values) throws IOException {
        if(values.length!=columns) throw new IllegalArgumentException("CSV column count "+values.length+" expected "+columns);
        for(int i=0;i<values.length;i++) {
            if(i>0)out.write(',');
            String value=values[i]==null?"":String.valueOf(values[i]);
            if(value.indexOf(',')>=0 || value.indexOf('"')>=0 || value.indexOf('\n')>=0 || value.indexOf('\r')>=0) {
                out.write('"');out.write(value.replace("\"","\"\""));out.write('"');
            } else out.write(value);
        }
        out.newLine();
    }
    public synchronized void row(Object... values) throws IOException {write(values); rows++;}
    public synchronized void flush() throws IOException {out.flush();}
    public long rows(){return rows;}
    public void close() throws IOException {out.close();}
}
