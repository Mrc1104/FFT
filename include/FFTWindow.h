#pragma once
#include <span>
#include <complex>
#include <vector>

struct Window
{
	using valueType = std::complex<double>;
	virtual ~Window() = default;
	virtual void operator()(std::span<valueType> input) = 0;
	virtual double coherent_gain() const noexcept = 0;
	virtual double power_sum() const noexcept = 0;
};

struct CachedWindow : public Window
{
	void operator()(std::span<valueType> input) final;
	double coherent_gain() const noexcept override;
	double power_sum() const noexcept override;
protected:
	virtual double compute_weights(double phase) const noexcept = 0;
private:
	void cache_weights(std::size_t size);
	std::vector<double> mutable weights_;
	double coherent_gain_{0.0};
	double power_sum_{0.0};
};

struct Rectangle : public Window
{
	void operator()(std::span<valueType> input) override;
	double coherent_gain() const noexcept override;
	double power_sum() const noexcept override;
private:
	double size_{0.0};
};

struct Hanning final : public CachedWindow
{
protected:
	double compute_weights(double phase) const noexcept override;
};

struct Hamming final : public CachedWindow
{
protected:
	double compute_weights(double phase) const noexcept override;
};

struct BlackmanHarris final : public CachedWindow
{
protected:
	double compute_weights(double phase) const noexcept override;
};

struct FlatTop final : public CachedWindow
{
protected:
	double compute_weights(double phase) const noexcept override;
};
