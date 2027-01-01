#ifndef IVP_U_REGION_INCLUDED
#define IVP_U_REGION_INCLUDED

#include <stddef.h>
#include <vector>

// The memory of one world. All the solver allocates for that world comes from here, and so do the objects of its
// host's that the solver refers to. The bytes of the parts, copied back to where they were, are the world as it was:
// every pointer between them is right again, and the region's own free lists, which lie in the first part, match.
// Memory is taken from the system in chunks that stay where they are until the region ends. One thread at a time.
class IVP_Region
{
public:
    IVP_Region();
    ~IVP_Region();

    void *allocate(size_t size); // at a multiple of 16
    // For any block of p_malloc. The region is the block's own, whatever the thread works for; none: NULL.
    static IVP_Region *of(const void *data);
    static size_t size_of(const void *data); // the bytes of a block of a region that can be used
    // Whether the block was of a region and is back there. Ends the program if it is not a block of p_malloc in use.
    static bool release(void *data);

    // What a copy has to hold, in this order.
    int parts() const;
    char *part(int index) const { return (char *)chunks_[index]; }
    size_t part_size(int index) const;
    // Whether parts of these sizes fit where they came from. True for every copy of this region.
    bool fits(const unsigned int *sizes, int count) const;

    enum { ALIGNMENT = 16 };
    // In front of every block of p_malloc, of a region or not.
    struct Block
    {
        unsigned short size_class;
        unsigned short in_use;
        unsigned int offset; // from the start of the chunk, in units of ALIGNMENT; 0: of no region
    };

private:
    enum { CHUNK_SIZE = 1 << 18, SMALL_CLASSES = 128, CLASSES = SMALL_CLASSES + 64 };
    struct Chunk
    {
        IVP_Region *region;
        size_t used, size;
    };
    // At the start of the first chunk, so that a copy has it.
    struct State
    {
        int current;    // the chunk that new blocks are cut from; the later ones hold nothing
        int blocks;     // in use
        void *free[CLASSES];
    };

    State *state() const { return (State *)(chunks_[0] + 1); }
    void add_chunk(size_t size);
    void clear();
    static size_t class_size(int size_class);

    std::vector<Chunk *> chunks_;

    IVP_Region(const IVP_Region &); // not to be copied: blocks have the address of theirs
    IVP_Region &operator=(const IVP_Region &);
};

// Which world's memory this thread takes: that of a region, or that of no world (a NULL region). Without a scope
// p_malloc ends the program, since memory outside its region would silently miss from a copy.
class IVP_Region_Scope
{
public:
    explicit IVP_Region_Scope(IVP_Region *region);
    ~IVP_Region_Scope();
    static IVP_Region *current();

private:
    IVP_Region *before_;
    bool known_before_;

    IVP_Region_Scope(const IVP_Region_Scope &);
    IVP_Region_Scope &operator=(const IVP_Region_Scope &);
};

#endif
