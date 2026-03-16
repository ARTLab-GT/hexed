#include <hexed/Printer.hpp>
#include <hexed/utils.hpp>

namespace hexed {

void Printer::operator()(std::string message, bool emph, bool replace) {
  print(emph, replace, message);
}

Compound_printer::Compound_printer(std::vector<std::shared_ptr<Printer>> p) : printers{p} {}

void Compound_printer::print(bool emph, bool replace, std::string message) {
  for (auto& printer : printers) if (printer) printer->print(emph, replace, message);
}

const Stream_printer::Format Stream_printer::default_format;

Stream_printer::Stream_printer(std::ostream& stream, bool use_escape_codes, Format emph_format)
: _stream{stream}, _format_code(""), _reset_code(""), _replace_code("\n")
{
  if (use_escape_codes) {
    std::string type_format = emph_format.type == unspecified_type ? "" : std::to_string(emph_format.type);
    if (emph_format.color == unspecified_color) emph_format.color = default_color;
    _format_code = format_str(100, "\x1b[%s;%i%im", type_format.c_str(),
                              3 + 6*emph_format.light + emph_format.background, emph_format.color);
    _reset_code = "\x1b[0m";
    _replace_code = "\x1b[G\x1b[K";
  }
}

void Stream_printer::print(bool emph, bool replace, std::string message) {
  #pragma omp critical
  {
    if (replace) _stream << _replace_code;
    _stream << (emph ? _format_code : "") << message << (emph ? _reset_code : "") << std::flush;
  }
}

Compound_printer printers::info(std::vector<std::shared_ptr<Printer>> {
  std::make_shared<Stream_printer>(std::cout, true, Stream_printer::Format {.type = Stream_printer::bold,
                                                                            .color = Stream_printer::green})
});

Compound_printer printers::warn(std::vector<std::shared_ptr<Printer>> {
  std::make_shared<Stream_printer>(std::cerr, true, Stream_printer::Format {.color = Stream_printer::yellow,
                                                                            .light = true})
});

Compound_printer printers::error(std::vector<std::shared_ptr<Printer>> {
  std::make_shared<Stream_printer>(std::cerr, true, Stream_printer::Format {.type = Stream_printer::bold,
                                                                            .color = Stream_printer::red})
});

Task_message::Task_message(Printer& p, std::string message, std::string sep0, std::string sep1)
: _printer(p)
, _sep1{sep1}
{
  _printer(message + "..." + sep0);
}

Task_message::~Task_message() {
  _printer(_sep1 + "done\n");
}

}
