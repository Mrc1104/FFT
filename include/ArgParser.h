#pragma once
#include <string>
#include <string_view>
#include <optional>
#include <algorithm>
#include <vector>
#include <charconv>
#include <iostream>
/// @author iain
class InputParser
{
public:
		using Iter = std::vector<std::string>::const_iterator;
        InputParser(int argc, char **argv)
		{
			for (int i = 1; i < argc; ++i)
				tokens.emplace_back(std::string(argv[i]));
		}
        bool cmdOptionExists(std::string_view option) const
		{
			using std::end;
			return find_token(option) != end(tokens);
		}
        std::optional<std::string_view> getCmdOption(std::string_view option) const
		{
			using std::end;
			auto iter = find_token(option);
			return (iter != end(tokens) && ++iter != end(tokens))
					? std::make_optional<std::string_view>(*iter)
					: std::nullopt;
		}
		template<typename T>
        std::optional<T> getCmdOption(std::string_view option) const
		{
			using std::end;
			std::optional<T> result;
			auto iter = find_token(option);
			if(iter != end(tokens) && ++iter != end(tokens)) {
				T tmp;
				auto [ptr, ec]	= std::from_chars( iter->data()
						, iter->data() + iter->size()
						, tmp);
				if(ec == std::errc())
					result = tmp;
				else {
					std::cerr << "InputParser::getCmdOption returned (";
					std::cerr << std::make_error_code(ec).message();
					std::cerr << ") when processing token (";
					std::cerr << option << ')' <<std::endl;
				}
			}
			return result;
		}
private:
		Iter find_token(std::string_view token) const
		{
			using std::begin, std::end;
    		return std::find(begin(tokens), end(tokens), token);
		}
        std::vector < std::string > tokens;
};


template<>
std::optional<std::string> InputParser::getCmdOption<std::string>(std::string_view option) const
{
	using std::end;
	auto iter = find_token(option);
	return (iter != end(tokens) && ++iter != end(tokens))
		    ? std::make_optional<std::string>(*iter)
			: std::nullopt;
}
