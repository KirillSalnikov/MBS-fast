#include "bigint/BigInteger.hh"

#include <cassert>
#include <climits>
#include <initializer_list>
#include <vector>

namespace {
struct Reserved : BigUnsigned {
    explicit Reserved(Index n) : BigUnsigned(0, n) {}
};

void checkStorage()
{
    using Words = NumberlikeArray<unsigned long>;
    const unsigned long words[] = {17, 1, ULONG_MAX, 23, 71, 8, 0, 7};
    std::vector<BigUnsigned> saved;
    for (unsigned n = 0; n <= 8; ++n) {
        Reserved reserved(n);
        assert(reserved.getCapacity() == n && reserved.getLength() == 0);
        Words original(words, n);
        Words copy(original);
        assert(copy == original && copy.blk != original.blk);
        for (unsigned k = 0; k <= 8; ++k) {
            Words assigned(words, k);
            assigned = copy;
            assigned = assigned;
            assert(assigned == original && assigned.blk != copy.blk);
            assigned.allocateAndCopy(k + 1);
            assert(assigned == original);
            if (n) {
                assigned.blk[0] = 9;
                assert(copy.blk[0] == 17 && original.blk[0] == 17);
            }
        }
        saved.emplace_back(words, n);
    }
    for (unsigned i = 0; i < saved.size(); ++i)
        assert(saved[i] == BigUnsigned(words, i));
}
}

int main()
{
    checkStorage();
    const unsigned long values[] = {0, 1, 2, 17, ULONG_MAX};
    for (unsigned long value : values)
    {
        for (unsigned long multiplier : values)
        {
            for (unsigned long addend : values)
            {
                BigUnsigned expected(value);
                expected = expected * BigUnsigned(multiplier)
                         + BigUnsigned(addend);
                BigUnsigned actual(value);
                actual.multiplyAdd(multiplier, addend);
                assert(actual == expected);
            }
        }
    }

    for (unsigned long base : {2UL, 17UL, 257UL})
    {
        BigInteger expected(0);
        BigInteger actual(0);
        for (int step = 0; step < 512; ++step)
        {
            const unsigned long digit =
                static_cast<unsigned long>(step % (base - 1) + 1);
            expected = (expected + BigInteger(digit)) * BigInteger(base);
            actual.multiplyAddNonnegative(base, digit*base);
            assert(actual == expected);
        }
    }
    return 0;
}
