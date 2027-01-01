// A region's bytes, copied back, undo what was allocated, freed and written since.
#include <ivp_physics.hxx>
#include <ivu_region.hxx>
#include <ivu_set.hxx>
#include <cstdio>
#include <cstring>
#include <string>
#include <vector>

#define CHECK(condition) do { if (!(condition)) { \
    std::fprintf(stderr, "check failed at line %d: %s\n", __LINE__, #condition); \
    return 1; } } while (0)

struct Node
{
    IVP_POOLED
public:
    Node *next;
    int value;
};

static std::vector<std::string> save(const IVP_Region &region)
{
    std::vector<std::string> copy;
    for (int i = 0; i < region.parts(); ++i)
        copy.push_back(std::string(region.part(i), region.part_size(i)));
    return copy;
}

static void restore(IVP_Region &region, const std::vector<std::string> &copy)
{
    for (size_t i = 0; i < copy.size(); ++i)
        memcpy(region.part((int)i), copy[i].data(), copy[i].size());
}

int main()
{
    IVP_Region region, other;
    IVP_Region_Scope scope(&region);
    const size_t empty = region.part_size(0);

    Node *first = NULL;
    IVP_U_Set<Node> *set = new IVP_U_Set<Node>(16); // hashes by address
    for (int i = 0; i < 1000; ++i)
    {
        Node *node = new Node;
        CHECK(((size_t)node & 15) == 0);
        node->next = first;
        node->value = i;
        first = node;
        set->add_element(node);
    }
    char *const text = (char *)p_malloc(100);
    memset(text, 'x', 100);
    Node *hole = first->next;
    first->next = hole->next;
    set->remove_element(hole);
    delete hole;
    const std::vector<std::string> copy = save(region);

    // Each of these also takes the freed block, other chunks, or both.
    Node *again[2];
    for (int round = 0; round < 2; ++round)
    {
        again[round] = new Node;
        again[round]->value = -1;
        first->value = -1;
        for (Node *node = first->next; node;)
        {
            Node *next = node->next;
            set->remove_element(node);
            delete node;
            node = next;
        }
        char *large = (char *)p_malloc(3 << 20);
        memset(large, 'y', 3 << 20);
        CHECK(region.parts() > 1 && IVP_Region::of(large) == &region);
        char *grown = (char *)p_realloc(text, 1 << 18);
        CHECK(grown[0] == 'x' && grown[99] == 'x');
        restore(region, copy);
        CHECK(save(region) == copy);
        CHECK(text[0] == 'x' && text[99] == 'x');
        for (Node *node = first; node; node = node->next)
            CHECK(set->find_element(node) == node && (node == first || node->value < 998));
        CHECK(first->value == 999 && set->n_elems() == 999);
    }
    CHECK(again[0] == hole && again[1] == hole);

    // A block goes back to its own region, whatever the thread works for.
    void *outside, *foreign;
    {
        IVP_Region_Scope none(NULL);
        outside = p_malloc(10);
        CHECK(!IVP_Region::of(outside));
        IVP_Region_Scope inner(&other);
        foreign = p_malloc(10);
        foreign = p_realloc(foreign, 5000);
        CHECK(IVP_Region::of(foreign) == &other);
    }
    CHECK(IVP_Region_Scope::current() == &region);
    p_free(outside);
    p_free(foreign);
    CHECK(other.part_size(0) == empty); // nothing is left in it
    return 0;
}
