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

#include "writer.h"
#include "util.h"
#include <string.h>

static size_t zlibGzipCompressMember(const char* src, size_t srcLen, int level,
                                     char* dst, size_t dstCap) {
	z_stream zs;
	memset(&zs, 0, sizeof(zs));
	if (deflateInit2(&zs, level, Z_DEFLATED, 16 + MAX_WBITS, 8, Z_DEFAULT_STRATEGY) != Z_OK) {
		return 0;
	}
	zs.next_in = reinterpret_cast<Bytef*>(const_cast<char*>(src));
	zs.avail_in = static_cast<uInt>(srcLen);
	zs.next_out = reinterpret_cast<Bytef*>(dst);
	zs.avail_out = static_cast<uInt>(dstCap);

	int ret = deflate(&zs, Z_FINISH);
	size_t outSize = (ret == Z_STREAM_END) ? static_cast<size_t>(zs.total_out) : 0;
	deflateEnd(&zs);
	return outSize;
}

Writer::Writer(Options* opt, string filename, int compression, bool isSTDOUT){
	mCompression = compression;
	mFilename = filename;
#ifdef HAVE_LIBDEFLATE
	mCompressor = NULL;
#endif
	mZipped = false;
	haveToClose = true;
	mBuffer = NULL;
	mBufDataLen = 0;
	mOptions = opt;
	mBufSize = mOptions->writerBufferSize;
	mSTDOUT = isSTDOUT;
	init();
}

Writer::~Writer(){
	flush();
	if(haveToClose) {
		close();
	}
}

void Writer::flush() {
	if(mBufDataLen > 0) {
		writeInternal(mBuffer, mBufDataLen);
		mBufDataLen = 0;
	}
}

string Writer::filename(){
	return mFilename;
}

void Writer::init(){
	mBuffer = (char*) malloc(mBufSize);
	if(mBuffer == NULL) {
		error_exit("Failed to allocate write buffer with size: " + to_string(mBufSize));
	}
	if(mSTDOUT) {
		mFP = stdout;
		return ;
	}
	if (ends_with(mFilename, ".gz")){
#ifdef HAVE_LIBDEFLATE
		if (!kdFastpForceZlib()) {
			mCompressor = libdeflate_alloc_compressor(mCompression);
			if(mCompressor == NULL) {
				error_exit("Failed to alloc libdeflate_alloc_compressor, please check the libdeflate library.");
			}
		}
#endif
		mZipped = true;
		mFP = fopen(mFilename.c_str(), "wb");
		if(mFP == NULL) {
			error_exit("Failed to write: " + mFilename);
		}
	} else {
		mFP = fopen(mFilename.c_str(), "wb");
		if(mFP == NULL) {
			error_exit("Failed to write: " + mFilename);
		}
	}
}

bool Writer::writeString(const string& str) {
	return write(str.data(), str.length());
}

bool Writer::writeString(string* str) {
	return write(str->data(), str->length());
}

bool Writer::write(const char* strdata, size_t size) {
	if(size + mBufDataLen > mBufSize)
		flush();
	if(size > mBufSize)
		return writeInternal(strdata, size);
	else {
		memcpy(mBuffer + mBufDataLen, strdata, size);
		mBufDataLen += size;
	}
	return true;
}

bool Writer::writeInternal(const char* strdata, size_t size) {
	bool status;

	if(mZipped){
#ifdef HAVE_LIBDEFLATE
		if (mCompressor != NULL) {
			size_t bound = libdeflate_gzip_compress_bound(mCompressor, size);
			void* out = malloc(bound);
			if (!out) error_exit("Failed to allocate gzip output buffer");
			size_t outsize = libdeflate_gzip_compress(mCompressor, strdata, size, out, bound);
			if(outsize == 0)
				status = false;
			else {
				size_t ret = fwrite(out, 1, outsize, mFP);
				status = ret == outsize;
			}
			free(out);
			return status;
		}
#endif
		size_t bound = compressBound(static_cast<uLong>(size)) + 64;
		char* out = static_cast<char*>(malloc(bound));
		if (!out) error_exit("Failed to allocate zlib gzip output buffer");
		size_t outsize = zlibGzipCompressMember(strdata, size, mCompression, out, bound);
		if (outsize == 0)
			status = false;
		else {
			size_t ret = fwrite(out, 1, outsize, mFP);
			status = ret == outsize;
		}
		free(out);
	}
	else{
		size_t ret = fwrite(strdata, 1, size, mFP);
		status = ret == size;
	}
	return status;
}

void Writer::close(){
	if (mZipped){
#ifdef HAVE_LIBDEFLATE
		if (mCompressor){
			libdeflate_free_compressor(mCompressor);
			mCompressor = NULL;
		}
#endif
	}
	if(mBuffer) {
		free(mBuffer);
		mBuffer = NULL;
	}
	if(mFP && !mSTDOUT) {
		fclose(mFP);
		mFP = NULL;
	}
}

bool Writer::isZipped(){
	return mZipped;
}
