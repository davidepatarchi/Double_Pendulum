#pragma once
#include <SFML/Graphics.hpp>

namespace pix {
// 1 m is 150 pixel: the fully stretched pendulum (2 m) fits in the 800x800
// window
inline constexpr int scale = 150;
} // namespace pix

float pix_pos_x(double x);
float pix_pos_y(double y);

sf::VertexArray drawArc(sf::Vector2f center, float radius, float start_angle,
                        float end_angle, sf::Color color);