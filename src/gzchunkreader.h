// gzchunkreader.h -- reads a gzip-compressed or plain text file in chunks of
// whole lines, so that several threads can parse it at once.

#ifndef __GZCHUNKREADER_H__
#define __GZCHUNKREADER_H__

#include <zlib.h>

#include <algorithm>
#include <cstddef>
#include <cstring>
#include <vector>

/// Text that starts at the beginning of a line and ends with '\n', except
/// that the last line of a file may lack it. Reusing one keeps its memory.
struct TextChunk {
    std::vector<char> buf;
    size_t size = 0;
    const char* data() const { return buf.data(); }
};

class GzChunkReader {
public:
    /// Chunks hold about chunkBytes of text, or one line if that is longer.
    GzChunkReader(const char* filename, size_t chunkBytes) : f(gzopen(filename, "rb")), chunkBytes(chunkBytes) {
        if (f) gzbuffer(f, 1 << 17);
    }
    ~GzChunkReader() { if (f) gzclose(f); }
    GzChunkReader(const GzChunkReader&) = delete;
    GzChunkReader& operator=(const GzChunkReader&) = delete;

    bool fail() const { return !f; }

    /// Puts the next lines in c. Returns false at the end of the file.
    bool next(TextChunk& c) {
        if (c.buf.size() < rest.size() + chunkBytes) c.buf.resize(rest.size() + chunkBytes);
        std::copy(rest.begin(), rest.end(), c.buf.begin());
        c.size = rest.size();
        rest.clear();
        while (f && !atEnd) {
            if (c.size == c.buf.size()) c.buf.resize(2 * c.buf.size());     // a line longer than the chunk
            const int n = gzread(f, c.buf.data() + c.size, unsigned(std::min(c.buf.size() - c.size, size_t(1) << 30)));
            if (n <= 0) { atEnd = true; break; }
            size_t end = c.size + size_t(n);
            const size_t old = c.size;
            c.size = end;
            while (end > old && c.buf[end - 1] != '\n') end--;
            if (end > old) {
                rest.assign(c.buf.begin() + end, c.buf.begin() + c.size);
                c.size = end;
                return true;
            }
        }
        return c.size > 0;
    }

private:
    gzFile f;
    const size_t chunkBytes;
    std::vector<char> rest;      // the start of a line whose end is not read yet
    bool atEnd = false;
};

#endif
