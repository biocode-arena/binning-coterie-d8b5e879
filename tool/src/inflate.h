// Self-contained DEFLATE (RFC 1951) decoder for BGZF blocks.
#pragma once
#include <cstddef>
#include <cstdint>

// Decodes exactly out_len bytes. Returns false on malformed input.
bool inflate_block(const uint8_t* in, size_t in_len, uint8_t* out, size_t out_len);
