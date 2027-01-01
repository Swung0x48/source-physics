#include <ivu_region.hxx>
#include <new>
#include <stdio.h>
#include <stdlib.h>

static thread_local IVP_Region *ivp_current_region = NULL;
static thread_local bool ivp_region_known = false;

static void ivp_region_error(const char *what)
{
    fprintf(stderr, "ivp: %s\n", what);
    fflush(stderr);
    abort();
}

IVP_Region_Scope::IVP_Region_Scope(IVP_Region *region) : before_(ivp_current_region), known_before_(ivp_region_known)
{
    ivp_current_region = region;
    ivp_region_known = true;
}

IVP_Region_Scope::~IVP_Region_Scope()
{
    ivp_current_region = before_;
    ivp_region_known = known_before_;
}

IVP_Region *IVP_Region_Scope::current()
{
    if (!ivp_region_known)
        ivp_region_error("memory was asked for without an IVP_Region_Scope: of which world?");
    return ivp_current_region;
}

static size_t ivp_round_up(size_t size)
{
    return (size + IVP_Region::ALIGNMENT - 1) & ~size_t(IVP_Region::ALIGNMENT - 1);
}

// Where the first block goes after a head of this size: its Block first, so that its data is aligned.
static size_t ivp_first_block(size_t head)
{
    return ivp_round_up(head + sizeof(IVP_Region::Block)) - sizeof(IVP_Region::Block);
}

static IVP_Region::Block *ivp_block_of(const void *data)
{
    return (IVP_Region::Block *)data - 1;
}

IVP_Region::IVP_Region()
{
    add_chunk(CHUNK_SIZE);
    clear();
}

IVP_Region::~IVP_Region()
{
    for (Chunk *chunk : chunks_)
        ::operator delete(chunk, std::align_val_t(ALIGNMENT));
}

void IVP_Region::add_chunk(size_t size)
{
    Chunk *chunk = (Chunk *)::operator new(size, std::align_val_t(ALIGNMENT));
    chunk->region = this;
    chunk->used = ivp_first_block(sizeof(Chunk));
    chunk->size = size;
    chunks_.push_back(chunk);
}

void IVP_Region::clear()
{
    *state() = State();
    chunks_[0]->used = ivp_first_block(sizeof(Chunk) + sizeof(State));
}

// Steps of one unit up to 2 KB, then four steps to a doubling.
size_t IVP_Region::class_size(int size_class)
{
    if (size_class < SMALL_CLASSES)
        return size_t(size_class + 1) * ALIGNMENT;
    size_class -= SMALL_CLASSES;
    return (size_t(SMALL_CLASSES) * ALIGNMENT / 4 * (5 + size_class % 4)) << (size_class / 4);
}

void *IVP_Region::allocate(size_t size)
{
    if (size > class_size(CLASSES - 1) - sizeof(Block))
        ivp_region_error("a block is too large for a region");
    size = ivp_round_up(size + sizeof(Block));
    int size_class = int(size / ALIGNMENT) - 1;
    if (size > size_t(SMALL_CLASSES) * ALIGNMENT)
        for (size_class = SMALL_CLASSES; class_size(size_class) < size; ++size_class)
            ;
    size = class_size(size_class);

    State &s = *state();
    ++s.blocks;
    if (void *data = s.free[size_class])
    {
        s.free[size_class] = *(void **)data;
        ivp_block_of(data)->in_use = 1;
        return data;
    }
    while (chunks_[s.current]->size - chunks_[s.current]->used < size)
    {
        const size_t head = ivp_first_block(sizeof(Chunk));
        if (s.current + 1 == (int)chunks_.size())
            add_chunk(head + size > CHUNK_SIZE ? head + size : size_t(CHUNK_SIZE));
        chunks_[++s.current]->used = head; // it may hold blocks that a copy put back has undone
    }
    Chunk *chunk = chunks_[s.current];
    Block *block = (Block *)((char *)chunk + chunk->used);
    chunk->used += size;
    block->size_class = (unsigned short)size_class;
    block->in_use = 1;
    block->offset = (unsigned int)(((char *)(block + 1) - (char *)chunk) / ALIGNMENT);
    return block + 1;
}

IVP_Region *IVP_Region::of(const void *data)
{
    const unsigned int offset = ivp_block_of(data)->offset;
    return offset ? ((const Chunk *)((const char *)data - size_t(offset) * ALIGNMENT))->region : NULL;
}

size_t IVP_Region::size_of(const void *data)
{
    return class_size(ivp_block_of(data)->size_class) - sizeof(Block);
}

bool IVP_Region::release(void *data)
{
    Block *block = ivp_block_of(data);
    if (block->in_use != 1)
        ivp_region_error("a block was freed that is not in use: freed twice, not of p_malloc, or made after the copy that is back now");
    block->in_use = 0;
    IVP_Region *region = of(data);
    if (!region)
        return false;
    State &s = *region->state();
    *(void **)data = s.free[block->size_class];
    s.free[block->size_class] = data;
    if (!--s.blocks)
        region->clear();
    return true;
}

int IVP_Region::parts() const
{
    return state()->current + 1;
}

size_t IVP_Region::part_size(int index) const
{
    return chunks_[index]->used;
}

bool IVP_Region::fits(const unsigned int *sizes, int count) const
{
    for (int i = 0; i < count; ++i)
        if (i >= (int)chunks_.size() || sizes[i] > chunks_[i]->size)
            return false;
    return count > 0;
}
