// Read the interval data for one diagram from triangle_eight_local.py.
constexpr int winning_id=25;
int factor_count(int id){
    switch(id){
        case 24: return 5;
        case 25: return 5;
        case 26: return 6;
        case 5: return 4;
        case 6: return 4;
        case 8: return 3;
        default: return 0;
    }
}
#include "junction_boxes.hpp"
