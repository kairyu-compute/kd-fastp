/*
MIT License

Copyright (c) 2021 Shifu Chen <chen@haplox.com>

Permission is hereby granted, free of charge, to any person obtaining a copy
of this software and associated documentation files (the "Software"), to deal
in the Software without restriction, including without limitation the rights
to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
copies of the Software, and to permit persons to whom the Software is
furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in all
copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
SOFTWARE.
*/

#include "fastqreader.h"
#include "util.h"
#include "bgzf.h"
#include <string.h>
#include <cassert>

#ifdef HAVE_LIBDEFLATE
#include <libdeflate.h>
#endif

#define FQ_BUF_DEFAULT_SIZE (1<<23)
#define ZLIB_IN_BUF_DEFAULT_SIZE (1<<20)
#define LIBDEFLATE_MAX_COMP_BYTES (4UL * 1024UL * 1024UL)
#define LIBDEFLATE_MAX_UNCOMP_BYTES (16UL * 1024UL * 1024UL)

FastqReader::FastqReader(string filename, bool hasQuality, bool phred64,
                         int bgzfThreadBudget, size_t readerBufSize, int maxBgzfRingSlots){
	mFilename = filename;
	mZipped = false;
	mZStreamInit = false;
	mZlibEof = false;
	memset(&mZStream, 0, sizeof(mZStream));
	mFile = NULL;
	mStdinMode = false;
	mFastqBufSize = (readerBufSize >= (1UL << 16)) ? readerBufSize : FQ_BUF_DEFAULT_SIZE;
	mFastqBuf = new char[mFastqBufSize];
	mBufDataLen = 0;
	mBufUsedLen = 0;
	mHasNoLineBreakAtEnd = false;
	mGzipInputBufferSize = (mFastqBufSize < ZLIB_IN_BUF_DEFAULT_SIZE) ? mFastqBufSize : ZLIB_IN_BUF_DEFAULT_SIZE;
	mGzipInputBuffer = new unsigned char[mGzipInputBufferSize];
	mMemDecompBuf = NULL;
	mMemDecompLen = 0;
	mMemDecompPos = 0;
	mCounter = 0;
	mPhred64 = phred64;
	mHasQuality = hasQuality;
	mGzipInputUsedBytes = 0;
	mReadPool = NULL;
	mBgzfReader = NULL;
	mBgzfThreadBudget = bgzfThreadBudget;
	mMaxBgzfRingSlots = maxBgzfRingSlots;
	init();
}

FastqReader::~FastqReader(){
	if (mBgzfReader) {
		delete mBgzfReader;
		mBgzfReader = NULL;
	}
	if (mZStreamInit) {
		inflateEnd(&mZStream);
		mZStreamInit = false;
	}
	close();
	delete[] mFastqBuf;
	delete[] mGzipInputBuffer;
	if (mMemDecompBuf) {
		delete[] mMemDecompBuf;
		mMemDecompBuf = NULL;
	}
}

bool FastqReader::hasNoLineBreakAtEnd() {
	return mHasNoLineBreakAtEnd;
}

void FastqReader::setReadPool(ReadPool* rp) {
	mReadPool = rp;
}

bool FastqReader::bufferFinished() {
	if (mBgzfReader) {
		return mBufDataLen == 0;  // BgzfMtReader returns 0 on EOF
	} else if (mMemDecompBuf) {
		return mMemDecompPos >= mMemDecompLen;
	} else if (mZipped) {
		return mZlibEof;
	} else {
		return eof();
	}
}

bool FastqReader::tryInitLibdeflateSingleMember() {
#ifdef HAVE_LIBDEFLATE
	if (kdFastpForceZlib() || mFile == NULL)
		return false;

	if (fseek(mFile, 0, SEEK_END) != 0)
		return false;
	long fsize = ftell(mFile);
	if (fsize < 18 || static_cast<size_t>(fsize) > LIBDEFLATE_MAX_COMP_BYTES) {
		fseek(mFile, 0, SEEK_SET);
		return false;
	}

	size_t maxUncomp = mFastqBufSize * 2;
	if (maxUncomp > LIBDEFLATE_MAX_UNCOMP_BYTES)
		maxUncomp = LIBDEFLATE_MAX_UNCOMP_BYTES;

	if (fseek(mFile, fsize - 4, SEEK_SET) != 0) {
		fseek(mFile, 0, SEEK_SET);
		return false;
	}
	unsigned char trailer[4];
	if (fread(trailer, 1, 4, mFile) != 4) {
		fseek(mFile, 0, SEEK_SET);
		return false;
	}
	uint32_t isize = static_cast<uint32_t>(trailer[0])
		| (static_cast<uint32_t>(trailer[1]) << 8)
		| (static_cast<uint32_t>(trailer[2]) << 16)
		| (static_cast<uint32_t>(trailer[3]) << 24);
	if (isize == 0 || static_cast<size_t>(isize) > maxUncomp) {
		fseek(mFile, 0, SEEK_SET);
		return false;
	}

	if (fseek(mFile, 0, SEEK_SET) != 0)
		return false;

	unsigned char* compBuf = new unsigned char[static_cast<size_t>(fsize)];
	size_t nread = fread(compBuf, 1, static_cast<size_t>(fsize), mFile);
	if (nread != static_cast<size_t>(fsize)) {
		delete[] compBuf;
		fseek(mFile, 0, SEEK_SET);
		return false;
	}

	libdeflate_decompressor* dec = libdeflate_alloc_decompressor();
	if (!dec) {
		delete[] compBuf;
		fseek(mFile, 0, SEEK_SET);
		return false;
	}

	char* outBuf = new char[isize];
	size_t actualIn = 0;
	size_t actualOut = 0;
	enum libdeflate_result res = libdeflate_gzip_decompress_ex(
		dec, compBuf, static_cast<size_t>(fsize),
		outBuf, static_cast<size_t>(isize),
		&actualIn, &actualOut);
	libdeflate_free_decompressor(dec);
	delete[] compBuf;

	if (res == LIBDEFLATE_SUCCESS && actualIn == static_cast<size_t>(fsize)) {
		mMemDecompBuf = outBuf;
		mMemDecompLen = actualOut;
		mMemDecompPos = 0;
		mGzipInputUsedBytes = static_cast<size_t>(fsize);
		return true;
	}

	delete[] outBuf;
	fseek(mFile, 0, SEEK_SET);
	return false;
#else
	return false;
#endif
}

void FastqReader::readToBufZlib() {
	mBufDataLen = 0;
	if (mZlibEof)
		return;

	mZStream.next_out = reinterpret_cast<Bytef*>(mFastqBuf);
	mZStream.avail_out = static_cast<uInt>(mFastqBufSize);

	while (mZStream.avail_out > 0) {
		if (mZStream.avail_in == 0) {
			size_t n = fread(mGzipInputBuffer, 1, mGzipInputBufferSize, mFile);
			mGzipInputUsedBytes += n;
			mZStream.next_in = mGzipInputBuffer;
			mZStream.avail_in = static_cast<uInt>(n);
			if (n == 0) {
				if (ferror(mFile)) {
					error_exit("zlib: I/O error reading gzip file: " + mFilename);
				}
				error_exit("zlib: unexpected EOF while decompressing file: " + mFilename);
			}
		}

		int ret = inflate(&mZStream, Z_NO_FLUSH);
		if (ret == Z_OK) {
			if (mZStream.avail_out == 0)
				break;
			continue;
		}
		if (ret == Z_STREAM_END) {
			// Check whether another concatenated gzip member follows.
			if (mZStream.avail_in == 0) {
				size_t n = fread(mGzipInputBuffer, 1, mGzipInputBufferSize, mFile);
				mGzipInputUsedBytes += n;
				mZStream.next_in = mGzipInputBuffer;
				mZStream.avail_in = static_cast<uInt>(n);
			}
			if (mZStream.avail_in == 0) {
				mZlibEof = true;
				break;
			}
			if (inflateReset(&mZStream) != Z_OK) {
				error_exit("zlib: failed to reset inflate for multi-member gzip: " + mFilename);
			}
			if (mZStream.avail_out == 0)
				break;
			continue;
		}
		error_exit("zlib: error decompressing gzip file: " + mFilename);
	}

	mBufDataLen = static_cast<int>(mFastqBufSize - mZStream.avail_out);
}

void FastqReader::readToBuf() {
	mBufDataLen = 0;
	if (mBgzfReader) {
		mBufDataLen = mBgzfReader->read(mFastqBuf, static_cast<int>(mFastqBufSize));
	} else if (mMemDecompBuf) {
		size_t remain = mMemDecompLen - mMemDecompPos;
		size_t toCopy = remain < mFastqBufSize ? remain : mFastqBufSize;
		if (toCopy > 0) {
			memcpy(mFastqBuf, mMemDecompBuf + mMemDecompPos, toCopy);
			mMemDecompPos += toCopy;
			mBufDataLen = static_cast<int>(toCopy);
		}
	} else if (mZipped) {
		readToBufZlib();
	} else {
		if (!eof())
			mBufDataLen = static_cast<int>(fread(mFastqBuf, 1, mFastqBufSize, mFile));
	}
	mBufUsedLen = 0;

	if (bufferFinished() && mBufDataLen > 0) {
		if (mFastqBuf[mBufDataLen - 1] != '\n')
			mHasNoLineBreakAtEnd = true;
	}
}

void FastqReader::init(){
	if (ends_with(mFilename, ".gz")){
		mFile = fopen(mFilename.c_str(), "rb");
		if(mFile == NULL) {
			error_exit("Failed to open file: " + mFilename);
		}

		// Check for BGZF format and use bounded parallel decompression if detected.
		if (isBgzf(mFile)) {
			fseek(mFile, 0, SEEK_SET);
			mBgzfReader = new BgzfMtReader(mFile, mBgzfThreadBudget, mMaxBgzfRingSlots);
			mZipped = true;
			readToBuf();
			return;
		}

		// Fast bounded single-member libdeflate path for compact gzip inputs.
		if (tryInitLibdeflateSingleMember()) {
			mZipped = true;
			readToBuf();
			return;
		}

		memset(&mZStream, 0, sizeof(mZStream));
		if (inflateInit2(&mZStream, 16 + MAX_WBITS) != Z_OK) {
			error_exit("zlib: failed to initialize gzip decoder for: " + mFilename);
		}
		mZStreamInit = true;
		mZlibEof = false;
		mZipped = true;
	}
	else {
		if(mFilename == "/dev/stdin") {
			mFile = stdin;
		}
		else
			mFile = fopen(mFilename.c_str(), "rb");
		if(mFile == NULL) {
			error_exit("Failed to open file: " + mFilename);
		}
		mZipped = false;
	}
	readToBuf();
}

void FastqReader::getBytes(size_t& bytesRead, size_t& bytesTotal) {
	if(mZipped) {
		if (mMemDecompBuf) {
			bytesRead = mGzipInputUsedBytes;
		} else {
			bytesRead = mGzipInputUsedBytes - mZStream.avail_in;
		}
	} else {
		bytesRead = ftell(mFile);
	}
	ifstream is(mFilename);
	is.seekg (0, is.end);
	bytesTotal = is.tellg();
}

void FastqReader::clearLineBreaks(char* line) {
	int readed = strlen(line);
	if(readed >=2 ){
		if(line[readed-1] == '\n' || line[readed-1] == '\r'){
			line[readed-1] = '\0';
			if(line[readed-2] == '\r')
				line[readed-2] = '\0';
		}
	}
}

bool FastqReader::eof() {
	return feof(mFile);
}

void FastqReader::getLine(string* line){
	int start = mBufUsedLen;
	if (start >= mBufDataLen) {
		if (bufferFinished()) {
			line->clear();
			return;
		}
		readToBuf();
		start = 0;
		if (mBufDataLen == 0) {
			line->clear();
			return;
		}
	}

	const char* nl = static_cast<const char*>(memchr(mFastqBuf + start, '\n', mBufDataLen - start));
	if (nl != NULL) {
		int end = static_cast<int>(nl - mFastqBuf);
		int len = end - start;
		if (len > 0 && mFastqBuf[end - 1] == '\r')
			len--;
		line->assign(mFastqBuf + start, len);
		mBufUsedLen = end + 1;
		return;
	}

	// No newline in current buffer: either EOF or line spans buffer boundary.
	if (bufferFinished()) {
		int len = mBufDataLen - start;
		if (len > 0 && mFastqBuf[mBufDataLen - 1] == '\r')
			len--;
		line->assign(mFastqBuf + start, len);
		mBufUsedLen = mBufDataLen;
		return;
	}

	line->assign(mFastqBuf + start, mBufDataLen - start);
	while (true) {
		readToBuf();
		if (mBufDataLen == 0) {
			if (!line->empty() && (*line)[line->size() - 1] == '\r')
				line->pop_back();
			mBufUsedLen = 0;
			return;
		}
		const char* nl2 = static_cast<const char*>(memchr(mFastqBuf, '\n', mBufDataLen));
		if (nl2 != NULL) {
			int end = static_cast<int>(nl2 - mFastqBuf);
			if (end > 0) {
				int len = end;
				if (mFastqBuf[end - 1] == '\r')
					len--;
				line->append(mFastqBuf, len);
			} else if (!line->empty() && (*line)[line->size() - 1] == '\r') {
				line->pop_back();
			}
			mBufUsedLen = end + 1;
			return;
		}
		line->append(mFastqBuf, mBufDataLen);
		if (bufferFinished()) {
			if (!line->empty() && (*line)[line->size() - 1] == '\r')
				line->pop_back();
			mBufUsedLen = mBufDataLen;
			return;
		}
	}
}

Read* FastqReader::read(){
	if(mBufUsedLen >= mBufDataLen && bufferFinished()) {
		return NULL;
	}

	string* name;
	string* sequence;
	string* strand;
	string* quality;

	Read* readInPool = NULL;
	if(mReadPool)
		readInPool = mReadPool->getOne();

	if(readInPool) {
		name = readInPool->mName;
		sequence = readInPool->mSeq;
		strand = readInPool->mStrand;
		quality = readInPool->mQuality;
	} else {
		name = new string();
		sequence = new string();
		strand = new string();
		quality = new string();
	}

	getLine(name);
	// name should start with @
	while((name->empty() && !(mBufUsedLen >= mBufDataLen && bufferFinished())) || (!name->empty() && (*name)[0]!='@')){
		getLine(name);
	}
	if(name->empty())
		return NULL;

	getLine(sequence);
	getLine(strand);
	getLine(quality);

	if (strand->empty() || (*strand)[0]!='+') {
		cerr << *name << endl;
		cerr << "Expected '+', got " << *strand << endl;
		cerr << "Your FASTQ may be invalid, please check the tail of your FASTQ file" << endl;
		return NULL;
	}

	if(quality->length() != sequence->length()) {
		cerr << "ERROR: sequence and quality have different length:" << endl;
		cerr << *name << endl;
		cerr << *sequence << endl;
		cerr << *strand << endl;
		cerr << *quality << endl;
		cerr << "Your FASTQ may be invalid, please check the tail of your FASTQ file" << endl;
		return NULL;
	}

	if(readInPool)
		return readInPool;
	else
		return new Read(name, sequence, strand, quality, mPhred64);
}

void FastqReader::close(){
	if (mFile){
		fclose(mFile);
		mFile = NULL;
	}
}

bool FastqReader::isZipFastq(string filename) {
	if (ends_with(filename, ".fastq.gz"))
		return true;
	else if (ends_with(filename, ".fq.gz"))
		return true;
	else if (ends_with(filename, ".fasta.gz"))
		return true;
	else if (ends_with(filename, ".fa.gz"))
		return true;
	else
		return false;
}

bool FastqReader::isFastq(string filename) {
	if (ends_with(filename, ".fastq"))
		return true;
	else if (ends_with(filename, ".fq"))
		return true;
	else if (ends_with(filename, ".fasta"))
		return true;
	else if (ends_with(filename, ".fa"))
		return true;
	else
		return false;
}

bool FastqReader::isZipped(){
	return mZipped;
}

bool FastqReader::test(){
	FastqReader reader1("testdata/R1.fq");
	FastqReader reader2("testdata/R1.fq");
	Read* r1 = NULL;
	Read* r2 = NULL;
	int i=0;
	while(true){
		i++;
		r1=reader1.read();
		r2=reader2.read();
		if(r1 == NULL || r2==NULL)
			break;
		r1->print();
		r2->print();
		delete r1;
		delete r2;
	}
	return true;
}

FastqReaderPair::FastqReaderPair(FastqReader* left, FastqReader* right){
	mLeft = left;
	mRight = right;
	mInterleaved = false;
}

FastqReaderPair::FastqReaderPair(string leftName, string rightName, bool hasQuality, bool phred64,
                                 bool interleaved, int bgzfThreadBudget,
                                 size_t readerBufSize, int maxBgzfRingSlots){
	mInterleaved = interleaved;
	mLeft = new FastqReader(leftName, hasQuality, phred64, bgzfThreadBudget, readerBufSize, maxBgzfRingSlots);
	if(mInterleaved)
		mRight = NULL;
	else
		mRight = new FastqReader(rightName, hasQuality, phred64, bgzfThreadBudget, readerBufSize, maxBgzfRingSlots);
}

FastqReaderPair::~FastqReaderPair(){
	if(mLeft){
		delete mLeft;
		mLeft = NULL;
	}
	if(mRight){
		delete mRight;
		mRight = NULL;
	}
}

void FastqReaderPair::read(ReadPair* pair){
	Read* l = mLeft->read();
	Read* r = NULL;
	if(mInterleaved)
		r = mLeft->read();
	else
		r = mRight->read();
	pair->setPair(l, r);
}
